#!/usr/bin/env Rscript
# Compare the PROFILES of several InSituType fits. Four checks:
#   1. how the fit rescaled the reference;
#   2. what the de novo clusters are;
#   3. whether pinned cells would choose their pinned type on likelihood alone;
#   4. given the counts, whether one platform correction can serve a reference built from
#      several atlases.
#
# Built for the retina refit's oligodendrocytes. 80b found that ~1,900 of the 2,130 cells the
# unanchored fit EARNED as Oligodendrocyte go to one de novo cluster in both anchored fits
# (79b `z`, union `a`). Both of those clusters are mostly the unanchored fit's own de novo `w`.
# The union held Oligodendrocyte's pinned cells fixed, so the move came from something every
# profile shares. One section per question:
#
#   1 RESCALE  With rescale = TRUE, refit = FALSE, a named type's fitted profile is its
#              reference column times a correction. This section decomposes
#              log2(fitted / reference) into a per-gene term plus a per-type term and reports
#              how much of it they explain: near 1 means one correction per gene, shared by
#              every type. It then shows how the --focus type's fitted profile moved between
#              fits on its own top genes.
#   2 DE NOVO  For each de novo cluster: its best reference match, its cosine to the --focus
#              type, and how much of the focus type's marker programme it carries, relative to
#              the fit's own focus profile.
#   3 PINNED   For each pinned type: how many of its pinned cells the LIKELIHOOD alone would
#              put there (argmax of $logliks). insitutype() overwrites every pinned cell's
#              label, so the label itself cannot answer this.
#   4 SOURCES  (--counts-h5) The reference merges three atlases, each with its own assay
#              offsets, but the gene term in section 1 is one number per gene. Using the pinned
#              cells' counts, this estimates the correction per gene separately within each
#              atlas's types. It then tests whether grouping types by atlas explains the ratios
#              better than random groupings of the same types do.
#
# Atlas and tissue are confounded (HRCA is retina, Allen is brain, Monavarfeshani is the
# ocular tissue around them), so section 4 can show THAT the atlases need different
# corrections, but not whether the difference is assay or biology.
#
# Terminology: "pinned cells" are InSituType's `anchors`; see CLAUDE.md.
#
# Usage:
#   Rscript compare_fit_profiles.R \
#       --fit unanchored=a.rds --fit 79b=b.rds --fit union=c.rds \
#       --reference retina_refit_panel.csv --focus Oligodendrocyte --output-dir out/ \
#       [--counts-h5 insitutype_input.h5 --anchors-from union]
#
# The first --fit is the baseline that later fits are compared against. --anchors-from
# (default: the last --fit) picks whose pinned cells section 4 measures.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

`%||%` <- function(a, b) if (is.null(a)) b else a
options(width = 200)   # Slurm logs have no terminal; keep tables on one line

DEFAULT_DENOVO_PATTERN <- "^[a-z]{1,3}$"
DEFAULT_SOURCE_PATTERN <- "^(HRCA|Mona|Allen)_"
MERGED_SOURCE <- "merged"
DEFAULT_TOP_GENES <- 25L
DEFAULT_N_MARKERS <- 20L
MARKER_MIN_SHARE <- 1e-3        # a marker must carry >= 0.1% of the focus profile
MARKER_EPS <- 1e-6              # keeps a marker's enrichment finite where other types are 0
DEFAULT_MIN_SHARE <- 1e-4       # section 4 uses a type's genes above 100 per million
DEFAULT_MIN_ANCHORS <- 20L      # InSituType's insufficient_anchors_thresh
DEFAULT_PERMUTATIONS <- 200L
PERMUTATION_SEED <- 1L
MIN_TYPES_PER_SOURCE_GENE <- 2L # a per-atlas factor from one type is just that type's noise
SIGNIFICANCE <- 0.05
BACKFIT_MAX_ITERS <- 500L
BACKFIT_TOL <- 1e-8
PSEUDOCOUNT <- 0.5
PURE_RESCALE_R2 <- 0.999
PROGRAMME_SHOWN <- 0.5          # also list any de novo cluster carrying >= half the programme
SHOW_TOP <- 12L
REPEATABLE <- "fit"

parse_args <- function(args) {
  out <- list(); i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[[i]])
    if (key == args[[i]] || i == length(args)) {
      stop(sprintf("expected `--name value`, got: %s", args[[i]]))
    }
    value <- args[[i + 1]]
    out[[key]] <- if (key %in% REPEATABLE) c(out[[key]], value) else value
    i <- i + 2
  }
  out
}

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
script_dir <- dirname(normalizePath(this_file))
source(file.path(script_dir, "reference_cosine.R"))

opt <- parse_args(commandArgs(trailingOnly = TRUE))
for (required in c("fit", "reference", "focus", "output-dir")) {
  if (is.null(opt[[required]])) stop(sprintf("--%s is required", required))
}
focus <- opt$focus
denovo_pattern <- opt[["denovo-pattern"]] %||% DEFAULT_DENOVO_PATTERN
source_pattern <- opt[["source-pattern"]] %||% DEFAULT_SOURCE_PATTERN
top_genes <- as.integer(opt[["top-genes"]] %||% DEFAULT_TOP_GENES)
n_markers <- as.integer(opt[["n-markers"]] %||% DEFAULT_N_MARKERS)
min_share <- as.numeric(opt[["min-share"]] %||% DEFAULT_MIN_SHARE)
min_anchors <- as.integer(opt[["min-anchors"]] %||% DEFAULT_MIN_ANCHORS)
n_perm <- as.integer(opt$permutations %||% DEFAULT_PERMUTATIONS)
out_dir <- opt[["output-dir"]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

specs <- opt$fit
if (!all(grepl("=", specs, fixed = TRUE))) stop("each --fit must be label=path")
fit_labels <- sub("=.*$", "", specs)
fit_paths <- sub("^[^=]*=", "", specs)
if (!all(nzchar(fit_labels))) stop("each --fit must be label=path, with a non-empty label")
if (anyDuplicated(fit_labels)) stop("--fit labels must be unique")
missing_paths <- fit_paths[!file.exists(fit_paths)]
if (length(missing_paths)) stop(sprintf("fit file not found: %s", paste(missing_paths, collapse = ", ")))
baseline <- fit_labels[[1]]
anchors_from <- opt[["anchors-from"]] %||% fit_labels[[length(fit_labels)]]
if (!anchors_from %in% fit_labels) stop(sprintf("--anchors-from %s is not a --fit label", anchors_from))

ref_dt <- fread(opt$reference)
ref <- as.matrix(ref_dt[, -1L])
rownames(ref) <- as.character(ref_dt[[1]])
storage.mode(ref) <- "double"
if (!focus %in% colnames(ref)) stop(sprintf("--focus %s is not a column of the reference", focus))
cat(sprintf("reference: %d genes x %d types (%s)\n", nrow(ref), ncol(ref), basename(opt$reference)))

# --- load each fit, keeping only what the sections need ----------------------------------
load_fit <- function(path, label) {
  message(sprintf("%s, reading %s (%s)", Sys.time(), label, path))
  res <- readRDS(path)
  if (is.null(res$profiles) || is.null(res$clust)) {
    stop(sprintf("%s: the fit has no $profiles or $clust", label))
  }
  P <- as.matrix(res$profiles)
  storage.mode(P) <- "double"
  named <- intersect(colnames(P), colnames(ref))
  denovo <- setdiff(grep(denovo_pattern, colnames(P), value = TRUE), named)
  unknown <- setdiff(colnames(P), c(named, denovo))
  if (length(unknown)) {
    stop(sprintf(paste0("%s: %d fitted profiles are neither reference types nor de novo letters ",
                        "(%s) -- is --reference the panel this fit used?"),
                 label, length(unknown), paste(head(unknown, 5), collapse = ", ")))
  }
  if (!focus %in% named) stop(sprintf("%s: --focus %s is not a fitted profile", label, focus))

  anchors <- res$anchors
  if (is.null(anchors)) {
    message(sprintf("NOTE: %s carries no $anchors, so it has no pinned cells to report", label))
    anchors <- character(0)
  }
  anchors <- anchors[!is.na(anchors)]
  anchors <- setNames(as.character(anchors), names(anchors))

  pinned <- NULL
  if (length(anchors) && !is.null(res$logliks)) {
    ll <- res$logliks
    if (is.null(rownames(ll))) {
      if (nrow(ll) != length(res$clust)) stop(sprintf("%s: $logliks rows do not match $clust", label))
      rownames(ll) <- names(res$clust)
    }
    ids <- intersect(names(anchors), rownames(ll))
    if (length(ids) < length(anchors)) {
      message(sprintf("NOTE: %s: %d pinned cells have no $logliks row", label,
                      length(anchors) - length(ids)))
    }
    rows <- ll[ids, , drop = FALSE]
    pinned <- data.table(cell_id = ids, pinned_type = anchors[ids],
                         argmax = colnames(rows)[max.col(rows, ties.method = "first")])
  } else if (length(anchors)) {
    message(sprintf("NOTE: %s carries no $logliks, so section 3 skips it", label))
  }
  sizes <- table(as.character(res$clust))
  rm(res); invisible(gc())
  list(label = label, P = P, named = named, denovo = denovo, sizes = sizes,
       anchors = anchors, pinned = pinned)
}
fits <- setNames(Map(load_fit, fit_paths, fit_labels), fit_labels)

named_all <- Reduce(union, lapply(fits, `[[`, "named"))
extra_ref <- setdiff(colnames(ref), named_all)
if (length(extra_ref)) {
  message(sprintf(paste0("WARNING: %d reference types are in no fit (%s) and are left out of ",
                         "every comparison. If that is unexpected, --reference is not the ",
                         "panel these fits used."),
                  length(extra_ref), paste(head(extra_ref, 5), collapse = ", ")))
  ref <- ref[, named_all, drop = FALSE]
}
genes <- Reduce(intersect, c(lapply(fits, function(f) rownames(f$P)), list(rownames(ref))))
if (!length(genes)) stop("the fits and the reference share no genes")
cat(sprintf("fits: %s (baseline %s); %d genes shared by every fit and the reference\n",
            paste(fit_labels, collapse = ", "), baseline, length(genes)))

# Least-squares fit of value ~ row_term[row] + col_term[col] by alternating group means.
# Both factors must have no empty levels.
backfit_additive <- function(value, row_f, col_f) {
  row_i <- as.integer(row_f); col_i <- as.integer(col_f)
  n_row <- tabulate(row_i, nlevels(row_f)); n_col <- tabulate(col_i, nlevels(col_f))
  a <- numeric(nlevels(row_f)); b <- numeric(nlevels(col_f))
  for (iter in seq_len(BACKFIT_MAX_ITERS)) {
    a_new <- as.vector(rowsum(value - b[col_i], row_i, reorder = TRUE)) / n_row
    b_new <- as.vector(rowsum(value - a_new[row_i], col_i, reorder = TRUE)) / n_col
    delta <- max(abs(a_new - a), abs(b_new - b))
    a <- a_new; b <- b_new
    if (delta < BACKFIT_TOL) break
  }
  resid <- value - a[row_i] - b[col_i]
  list(row = setNames(a, levels(row_f)), col = setNames(b, levels(col_f)), rss = sum(resid^2),
       r2 = 1 - sum(resid^2) / sum((value - mean(value))^2), iters = iter)
}

as_factor <- function(x) droplevels(factor(x))

write_csv <- function(dt, name) {
  fwrite(dt, file.path(out_dir, name))
}

# --- 1. RESCALE -------------------------------------------------------------------------
cat("\n================ 1. RESCALE: log2(fitted named profile / reference) ================\n")
summary_rows <- list(); type_rows <- list(); gene_factor <- list()
for (f in fits) {
  P <- f$P[genes, f$named, drop = FALSE]
  R <- ref[genes, f$named, drop = FALSE]
  ok <- P > 0 & R > 0
  idx <- which(ok, arr.ind = TRUE)
  value <- log2(P[ok]) - log2(R[ok])
  fit <- backfit_additive(value, as_factor(genes[idx[, 1]]), as_factor(f$named[idx[, 2]]))
  centre <- stats::median(fit$row)
  gene_factor[[f$label]] <- fit$row - centre
  pinned_n <- table(factor(f$anchors, levels = f$named))
  type_rows[[f$label]] <- data.table(fit = f$label, type = names(fit$col),
                                     type_scale_log2 = unname(fit$col + centre),
                                     n_pinned = as.integer(pinned_n[names(fit$col)]))
  summary_rows[[f$label]] <- data.table(fit = f$label, entries = length(value), r2 = fit$r2,
                                        resid_sd_log2 = sqrt(fit$rss / length(value)))
  cat(sprintf("%-12s gene + type terms explain %.4f of %d entries (residual sd %.3g log2)\n",
              f$label, fit$r2, length(value), sqrt(fit$rss / length(value))))
}
rescale_summary <- rbindlist(summary_rows)
if (all(rescale_summary$r2 >= PURE_RESCALE_R2)) {
  cat("=> every fit's named profiles are the reference x one factor per gene x one scale per",
      "type.\n   The per-gene factor is shared by every type, so it moves every profile at once.\n")
} else {
  cat("=> NOT a pure gene x type rescale in every fit: named profiles were also changed",
      "type by type.\n")
}
write_csv(rescale_summary, "rescale_summary.csv")

type_scale <- dcast(rbindlist(type_rows), type ~ fit, value.var = c("type_scale_log2", "n_pinned"))
write_csv(type_scale, "rescale_type_scale.csv")
cat("\nPer-type scale (log2) and pinned cells -- a never-pinned type relies on the shared",
    "factor alone:\n")
setorderv(type_scale, paste0("type_scale_log2_", baseline))
print(type_scale, nrows = Inf, digits = 3)

gene_dt <- data.table(gene = genes)
for (lab in fit_labels) gene_dt[[lab]] <- unname(gene_factor[[lab]][genes])
# A per-gene factor is only defined up to a constant (it trades against the type scales), so
# a change between fits is read relative to the typical gene: centre the difference.
for (lab in setdiff(fit_labels, baseline)) {
  d <- gene_dt[[lab]] - gene_dt[[baseline]]
  ok <- is.finite(d)
  d <- d - stats::median(d[ok])
  gene_dt[[paste0("moved_", lab, "_vs_", baseline)]] <- d
  cat(sprintf("\ngene factors, %s vs %s: r = %.3f over %d genes; %d genes moved >= 2x relative to the typical gene\n",
              lab, baseline, stats::cor(gene_dt[[lab]][ok], gene_dt[[baseline]][ok]),
              sum(ok), sum(abs(d[ok]) >= 1)))
}
write_csv(gene_dt, "rescale_gene_factor.csv")

ref_share <- ref[genes, focus] / sum(ref[genes, focus])
top <- names(sort(ref_share, decreasing = TRUE))[seq_len(min(top_genes, length(genes)))]
focus_dt <- data.table(gene = top, ref_share = unname(ref_share[top]))
for (f in fits) {
  share <- f$P[genes, focus] / sum(f$P[genes, focus])
  focus_dt[[paste0("share_", f$label)]] <- unname(share[top])
}
for (lab in setdiff(fit_labels, baseline)) {
  focus_dt[[paste0("log2_", lab, "_vs_", baseline)]] <-
    log2(focus_dt[[paste0("share_", lab)]] / focus_dt[[paste0("share_", baseline)]])
}
write_csv(focus_dt, "focus_profile.csv")
cat(sprintf("\n%s's fitted profile on its top %d reference genes (share of expected counts):\n",
            focus, length(top)))
print(focus_dt, nrows = Inf, digits = 3)
base_focus <- fits[[baseline]]$P[genes, focus]
for (f in fits) {
  pf <- f$P[genes, focus]
  cat(sprintf("%-12s %s: %.1f expected counts in total; cosine to %s's = %.4f, to the reference = %.4f\n",
              f$label, focus, sum(pf), baseline,
              sum(pf * base_focus) / sqrt(sum(pf^2) * sum(base_focus^2)),
              sum(pf * ref[genes, focus]) / sqrt(sum(pf^2) * sum(ref[genes, focus]^2))))
}

# --- 2. DE NOVO --------------------------------------------------------------------------
ref_g <- ref[genes, , drop = FALSE]
ref_g_share <- sweep(ref_g, 2, colSums(ref_g), "/")
others <- setdiff(colnames(ref_g_share), focus)
enrich <- ref_g_share[, focus] / (rowMeans(ref_g_share[, others, drop = FALSE]) + MARKER_EPS)
candidates <- names(enrich)[ref_g_share[, focus] >= MARKER_MIN_SHARE]
if (!length(candidates)) stop(sprintf("%s has no gene above %.4f of its profile", focus, MARKER_MIN_SHARE))
markers <- head(names(sort(enrich[candidates], decreasing = TRUE)), n_markers)
cat(sprintf("\n================ 2. DE NOVO clusters vs the reference ================\n"))
cat(sprintf("%s marker programme (%d genes most enriched over the other reference types):\n  %s\n",
            focus, length(markers), paste(markers, collapse = ", ")))
cat(sprintf("  the reference %s puts %.1f%% of its expected counts on them\n",
            focus, 100 * sum(ref_g_share[markers, focus])))

denovo_rows <- list()
for (f in fits) {
  Pg <- f$P[genes, , drop = FALSE]
  focus_programme <- sum(Pg[markers, focus]) / sum(Pg[, focus])
  cat(sprintf("\n%s: the fitted %s puts %.1f%% on them (programme = 1 by definition below)\n",
              f$label, focus, 100 * focus_programme))
  if (!length(f$denovo)) { cat("  no de novo clusters\n"); next }
  D <- Pg[, f$denovo, drop = FALSE]
  D_cells <- Matrix(t(D), sparse = TRUE)
  cos_ref <- cosine_cells_to_profiles(D_cells, ref_g)
  cos_fitted_focus <- cosine_cells_to_profiles(D_cells, Pg[, focus, drop = FALSE])[, 1]
  ranked <- t(apply(cos_ref, 1, function(v) order(v, decreasing = TRUE)[1:2]))
  n_cells <- as.integer(f$sizes[f$denovo]); n_cells[is.na(n_cells)] <- 0L
  dt <- data.table(
    fit = f$label, cluster = f$denovo, n_cells = n_cells, profile_sum = colSums(D),
    best_ref = colnames(cos_ref)[ranked[, 1]],
    best_cos = cos_ref[cbind(seq_len(nrow(cos_ref)), ranked[, 1])],
    second_ref = colnames(cos_ref)[ranked[, 2]],
    second_cos = cos_ref[cbind(seq_len(nrow(cos_ref)), ranked[, 2])],
    cos_focus_ref = cos_ref[, focus],
    cos_focus_fitted = cos_fitted_focus,
    focus_programme = (colSums(D[markers, , drop = FALSE]) / colSums(D)) / focus_programme)
  setorder(dt, -n_cells)
  shown <- dt[seq_len(min(SHOW_TOP, .N))]
  extra <- dt[!cluster %in% shown$cluster & (focus_programme >= PROGRAMME_SHOWN | best_ref == focus)]
  print(rbind(shown, extra)[, !"fit"], nrows = Inf, digits = 3)
  denovo_rows[[f$label]] <- dt
}
if (length(denovo_rows)) write_csv(rbindlist(denovo_rows), "denovo_vs_reference.csv")

# --- 3. PINNED ---------------------------------------------------------------------------
cat("\n================ 3. PINNED cells: would the likelihood alone pick the pinned type? ================\n")
pinned_rows <- list()
for (f in fits) {
  if (is.null(f$pinned)) next
  p <- f$pinned
  per_type <- p[, .(n_pinned = .N, n_argmax_same = sum(argmax == pinned_type, na.rm = TRUE)),
                by = pinned_type]
  away <- p[is.na(argmax) | argmax != pinned_type, .N, by = .(pinned_type, argmax)]
  setorder(away, pinned_type, -N)
  away <- away[, .(top_argmax_instead = argmax[1], n_top_instead = N[1]), by = pinned_type]
  per_type <- merge(per_type, away, by = "pinned_type", all.x = TRUE)
  per_type[, pct_same := round(100 * n_argmax_same / n_pinned, 1)]
  setorder(per_type, pct_same)
  cat(sprintf("\n%s: %d pinned cells, %.1f%% have their pinned type as likelihood argmax\n",
              f$label, nrow(p), 100 * per_type[, sum(n_argmax_same)] / nrow(p)))
  print(per_type, nrows = Inf)
  per_type[, fit := f$label]
  setcolorder(per_type, "fit")
  pinned_rows[[f$label]] <- per_type
}
if (length(pinned_rows)) write_csv(rbindlist(pinned_rows, fill = TRUE), "pinned_argmax.csv")

# --- 4. SOURCES --------------------------------------------------------------------------
if (!is.null(opt[["counts-h5"]])) {
  cat(sprintf("\n================ 4. SOURCES: one correction per gene, or one per atlas? ================\n"))
  source(file.path(script_dir, "read_anchor_h5.R"))
  af <- fits[[anchors_from]]
  if (!length(af$anchors)) stop(sprintf("--anchors-from %s has no pinned cells", anchors_from))
  counts <- read_anchor_h5(opt[["counts-h5"]])
  ids <- intersect(names(af$anchors), rownames(counts$x))
  if (length(ids) < length(af$anchors)) {
    message(sprintf("NOTE: %d of %s's pinned cells are not in %s", length(af$anchors) - length(ids),
                    anchors_from, basename(opt[["counts-h5"]])))
  }
  g4 <- intersect(genes, colnames(counts$x))
  x <- counts$x[ids, g4, drop = FALSE]
  neg <- counts$neg[ids]
  rm(counts); invisible(gc())

  cell_type <- af$anchors[ids]
  per_type_n <- table(cell_type)
  usable <- intersect(names(per_type_n)[per_type_n >= min_anchors], colnames(ref))
  source_of <- function(types) {
    m <- regexpr(source_pattern, types)
    out <- rep(MERGED_SOURCE, length(types))
    out[m > 0] <- sub("_$", "", regmatches(types, m))
    setNames(out, types)
  }
  type_source <- source_of(usable)

  grp <- factor(cell_type, levels = usable)
  member <- which(!is.na(grp))
  indicator <- sparseMatrix(i = member, j = as.integer(grp[member]), x = 1,
                            dims = c(length(ids), length(usable)))
  summed <- as.matrix(Matrix::t(indicator) %*% x)                 # types x genes
  background <- as.vector(Matrix::t(indicator) %*% neg)           # per type, per gene
  summed <- pmax(sweep(summed, 1, background, "-"), 0)
  observed <- sweep(summed + PSEUDOCOUNT, 1, rowSums(summed + PSEUDOCOUNT), "/")
  rownames(observed) <- usable
  reference <- t(sweep(ref[g4, usable, drop = FALSE], 2, colSums(ref[g4, usable, drop = FALSE]), "/"))
  use <- reference >= min_share
  idx <- which(use, arr.ind = TRUE)
  entries <- data.table(type = usable[idx[, 1]], gene = g4[idx[, 2]],
                        value = log2(observed[use]) - log2(reference[use]))
  entries[, atlas := unname(type_source[type])]

  cat(sprintf("pinned cells from %s: %d cells over %d types with >= %d pinned cells\n",
              anchors_from, sum(per_type_n[usable]), length(usable), min_anchors))
  for (s in sort(unique(type_source))) {
    cat(sprintf("  %-7s %s\n", s, paste(names(type_source)[type_source == s], collapse = ", ")))
  }

  pooled_all <- backfit_additive(entries$value, as_factor(entries$gene), as_factor(entries$type))
  pooled_factor <- pooled_all$row - stats::median(pooled_all$row)
  insitutype_factor <- gene_factor[[anchors_from]]
  shared_genes <- intersect(names(pooled_factor), names(insitutype_factor))
  cat(sprintf(paste0("cross-check: the per-gene correction rebuilt here from the counts tracks ",
                     "the one %s applied (section 1): r = %.3f over %d genes\n"),
              anchors_from, stats::cor(pooled_factor[shared_genes], insitutype_factor[shared_genes]),
              length(shared_genes)))

  single <- entries[atlas != MERGED_SOURCE]
  types_per_atlas <- single[, .(n_types = uniqueN(type)), by = atlas]
  if (nrow(types_per_atlas[n_types >= MIN_TYPES_PER_SOURCE_GENE]) < 2) {
    cat("fewer than two atlases have enough single-atlas types; the test needs at least two\n")
  } else {
    type_f <- as_factor(single$type)
    pooled <- backfit_additive(single$value, as_factor(single$gene), type_f)
    gene_atlas_f <- function(atlas) as_factor(paste(single$gene, atlas, sep = "\r"))
    by_atlas <- backfit_additive(single$value, gene_atlas_f(single$atlas), type_f)
    gain <- 1 - by_atlas$rss / pooled$rss

    atlas_of_type <- unique(single[, .(type, atlas)])
    set.seed(PERMUTATION_SEED)
    null_gain <- vapply(seq_len(n_perm), function(k) {
      shuffled <- setNames(sample(atlas_of_type$atlas), atlas_of_type$type)
      1 - backfit_additive(single$value, gene_atlas_f(shuffled[single$type]), type_f)$rss / pooled$rss
    }, numeric(1))
    p_value <- (1 + sum(null_gain >= gain)) / (1 + n_perm)
    null_q <- stats::quantile(null_gain, c(0.5, 0.95), names = FALSE)

    cat(sprintf("single-atlas types: %d entries; one factor per gene explains %.3f of log2(observed/reference)\n",
                nrow(single), pooled$r2))
    cat(sprintf("one factor per gene PER ATLAS cuts the residual by %.3f (random atlas groupings: median %.3f, 95th pct %.3f; p = %.3g over %d)\n",
                gain, null_q[[1]], null_q[[2]], p_value, n_perm))
    if (p_value <= SIGNIFICANCE && gain > null_q[[2]]) {
      cat("=> the atlases need different corrections: one pooled factor per gene is a compromise\n",
          "  between them, weighted by how many pinned cells each atlas's types contribute.\n")
    } else {
      cat("=> no evidence that the atlases need separate corrections at this resolution\n")
    }
    write_csv(data.table(entries = nrow(single), r2_pooled = pooled$r2, gain_by_atlas = gain,
                         null_median = null_q[[1]], null_q95 = null_q[[2]], p_value = p_value,
                         permutations = n_perm),
              "source_test.csv")

    support <- single[, .(n_types = uniqueN(type)), by = .(gene, atlas)]
    atlas_factor <- data.table(key_ = names(by_atlas$row), factor_log2 = unname(by_atlas$row))
    atlas_factor[, c("gene", "atlas") := tstrsplit(key_, "\r", fixed = TRUE)][, key_ := NULL]
    atlas_factor <- merge(atlas_factor, support, by = c("gene", "atlas"))
    atlas_factor <- atlas_factor[n_types >= MIN_TYPES_PER_SOURCE_GENE]
    # Each atlas's factors carry an arbitrary offset (it trades against that atlas's type
    # scales), so compare them after centring each atlas on its median gene.
    atlas_factor[, factor_log2 := factor_log2 - stats::median(factor_log2), by = atlas]
    wide <- dcast(atlas_factor, gene ~ atlas, value.var = "factor_log2")
    write_csv(atlas_factor, "source_gene_factor.csv")

    atlases <- setdiff(names(wide), "gene")
    pair_rows <- list()
    for (i in seq_along(atlases)) for (j in seq_along(atlases)) if (i < j) {
      a <- wide[[atlases[i]]]; b <- wide[[atlases[j]]]
      ok <- is.finite(a) & is.finite(b)
      if (sum(ok) < 3) next
      d <- a[ok] - b[ok]
      pair_rows[[length(pair_rows) + 1]] <- data.table(
        atlas_a = atlases[i], atlas_b = atlases[j], genes = sum(ok),
        r = stats::cor(a[ok], b[ok]), median_abs_log2_diff = stats::median(abs(d)),
        pct_genes_2x_apart = 100 * mean(abs(d) >= 1))
    }
    if (length(pair_rows)) {
      pairs <- rbindlist(pair_rows)
      write_csv(pairs, "source_pairs.csv")
      cat("\nper-gene corrections, atlas against atlas (genes each atlas measures in >= 2 types):\n")
      print(pairs, digits = 3)
    }
    marker_view <- wide[gene %in% markers]
    marker_view[, pooled := unname(pooled_factor[gene])]
    if (nrow(marker_view)) {
      cat(sprintf("\n%s marker genes: pooled correction vs each atlas's (log2, centred):\n", focus))
      print(marker_view, nrows = Inf, digits = 3)
    }
  }
}

cat(sprintf("\nWrote %s/\n", out_dir))

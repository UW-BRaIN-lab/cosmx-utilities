#!/usr/bin/env Rscript
# Test for compare_fit_profiles.R.
#
# The fixture is the retina oligodendrocyte story, built so each section has a known answer:
#
#   * Both fits rescale the reference EXACTLY as reference x gene factor x type scale, so
#     section 1 must report R^2 ~ 1. The second fit's gene factor is the first's with the
#     oligodendrocyte marker genes cut 4x, as a shared correction would do it. Section 1 must
#     see that drop (log2 -2) on those genes, and section 2 must show the de novo cluster `z`
#     (real oligodendrocytes at the OLD calibration) carrying MORE of the marker programme
#     than the fit's own, weakened Oligodendrocyte profile.
#   * In the first fit, 25 of 30 pinned oligodendrocytes have the de novo `w` as likelihood
#     argmax. Their label still says Oligodendrocyte, because the overwrite put it there.
#   * Section 4 gets two sets of counts. In one, each atlas's types follow a different
#     correction per gene; in the other, they all follow the second fit's correction. The test
#     must flag the first and not the second, and in the second it must rebuild the fit's
#     correction from the counts (the cross-check).
#
#   Rscript pipeline/R/tests/test_compare_fit_profiles.R

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(hdf5r)
})

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SCRIPT <- file.path(dirname(dirname(normalizePath(this_file))), "compare_fit_profiles.R")
stopifnot("cannot locate the script under test" = file.exists(SCRIPT))

set.seed(7)
N_GENES <- 80L
FOCUS <- "Oligodendrocyte"
MARKER_DROP_LOG2 <- -2
DEPTH <- 3000L
PINNED_PER_TYPE <- 30L

genes <- sprintf("G%03d", seq_len(N_GENES))
single_types <- c(sprintf("HRCA_t%d", 1:3), sprintf("Mona_t%d", 1:3), sprintf("Allen_t%d", 1:3))
types <- c(single_types, FOCUS)
ref <- matrix(rgamma(N_GENES * length(types), shape = 2, rate = 1), N_GENES, length(types),
              dimnames = list(genes, types))
# each type gets its own block of 7 strongly expressed genes; the focus gets the last block
for (k in seq_along(types)) ref[(k - 1) * 7 + 1:7, k] <- ref[(k - 1) * 7 + 1:7, k] + 60
focus_markers <- genes[(length(types) - 1) * 7 + 1:7]

gamma1 <- 2^rnorm(N_GENES, 0, 0.7); names(gamma1) <- genes
gamma2 <- gamma1; gamma2[focus_markers] <- gamma2[focus_markers] * 2^MARKER_DROP_LOG2
type_scale <- setNames(2^rnorm(length(types), 0, 0.5), types)
rescaled <- function(gamma) sweep(ref * gamma, 2, type_scale, "*")

flat <- rowMeans(ref)
fit1_profiles <- cbind(rescaled(gamma1), w = ref[, FOCUS] * gamma1 * 1.3, s = flat)
fit2_profiles <- cbind(rescaled(gamma2), z = ref[, FOCUS] * gamma1 * 1.3, i = flat)

make_fit <- function(profiles, denovo_big, pinned_focus_argmax_away, away_to) {
  pinned_ids <- character(0); pinned_type <- character(0)
  for (t in types) {
    ids <- sprintf("CELL_%s_%02d", t, seq_len(PINNED_PER_TYPE))
    pinned_ids <- c(pinned_ids, ids); pinned_type <- c(pinned_type, rep(t, PINNED_PER_TYPE))
  }
  free_ids <- sprintf("CELL_free_%03d", 1:300)
  cell_ids <- c(pinned_ids, free_ids)
  clust <- setNames(c(pinned_type, rep(denovo_big, 200), rep(colnames(profiles)[ncol(profiles)], 100)),
                    cell_ids)
  anchors <- setNames(c(pinned_type, rep(NA, length(free_ids))), cell_ids)
  ll <- matrix(-100, length(cell_ids), ncol(profiles), dimnames = list(cell_ids, colnames(profiles)))
  ll[cbind(seq_along(cell_ids), match(clust, colnames(profiles)))] <- -1
  focus_cells <- which(pinned_type == FOCUS)
  away <- focus_cells[seq_len(pinned_focus_argmax_away)]
  ll[away, FOCUS] <- -5
  ll[away, away_to] <- -1
  list(clust = clust, prob = setNames(rep(0.9, length(cell_ids)), cell_ids),
       profiles = profiles, logliks = ll, anchors = anchors)
}

tmp <- tempfile("fitprofiles"); dir.create(tmp)
saveRDS(make_fit(fit1_profiles, "w", 25L, "w"), file.path(tmp, "fit1.rds"))
fit2 <- make_fit(fit2_profiles, "z", 20L, "z")
saveRDS(fit2, file.path(tmp, "fit2.rds"))
fwrite(data.table(gene = genes, ref), file.path(tmp, "reference.csv"))

write_counts <- function(path, atlas_gamma) {
  ids <- names(fit2$anchors)
  types_of <- fit2$anchors
  counts <- matrix(0, N_GENES, length(ids), dimnames = list(genes, ids))
  for (j in seq_along(ids)) {
    t <- types_of[[j]]
    if (is.na(t)) { counts[, j] <- rpois(N_GENES, 2); next }
    atlas <- sub("_.*$", "", t); if (!atlas %in% names(atlas_gamma)) atlas <- "merged"
    share <- ref[, t] * atlas_gamma[[atlas]]
    counts[, j] <- rpois(N_GENES, DEPTH * share / sum(share))
  }
  sp <- as(as(counts, "dgCMatrix"), "generalMatrix")
  f <- H5File$new(path, mode = "w")
  g <- f$create_group("counts")
  g[["data"]] <- as.double(sp@x); g[["indices"]] <- as.integer(sp@i)
  g[["indptr"]] <- as.integer(sp@p); g[["shape"]] <- as.integer(dim(sp))
  f[["genes"]] <- genes; f[["cell_id"]] <- ids
  f[["neg"]] <- rep(0.01, length(ids))
  f$close_all()
}
deviate <- function() gamma2 * 2^rnorm(N_GENES, 0, 1)
write_counts(file.path(tmp, "by_atlas.h5"),
             list(HRCA = deviate(), Mona = deviate(), Allen = deviate(), merged = gamma2))
write_counts(file.path(tmp, "pooled.h5"),
             list(HRCA = gamma2, Mona = gamma2, Allen = gamma2, merged = gamma2))

run <- function(name, ..., expect_ok = TRUE) {
  out <- file.path(tmp, name)
  args <- c(SCRIPT, "--fit", paste0("unanchored=", file.path(tmp, "fit1.rds")),
            "--fit", paste0("anchored=", file.path(tmp, "fit2.rds")),
            "--reference", file.path(tmp, "reference.csv"), "--focus", FOCUS,
            "--output-dir", out, ...)
  log <- system2("Rscript", args, stdout = TRUE, stderr = TRUE)
  status <- attr(log, "status")
  if (expect_ok && !is.null(status)) {
    cat(log, sep = "\n"); stop(sprintf("run %s failed", name))
  }
  list(log = paste(log, collapse = "\n"), status = status, out = out)
}

r <- run("by_atlas", "--counts-h5", file.path(tmp, "by_atlas.h5"), "--n-markers", "7")
cat(r$log, "\n", sep = "")

# --- 1. RESCALE --------------------------------------------------------------
s <- fread(file.path(r$out, "rescale_summary.csv"))
stopifnot("an exact gene x type rescale must be recognised" = all(s$r2 > 0.9999))
stopifnot("the verdict must say one factor per gene" = grepl("one factor per gene x one scale", r$log))
gf <- fread(file.path(r$out, "rescale_gene_factor.csv"))
moved <- gf$moved_anchored_vs_unanchored
names(moved) <- gf$gene
stopifnot("the focus markers' shared factor must drop by 2 log2 against the typical gene" =
            all(abs(moved[focus_markers] - MARKER_DROP_LOG2) < 1e-6))
stopifnot("no other gene's factor may move" =
            all(abs(moved[setdiff(genes, focus_markers)]) < 1e-6))
stopifnot("the report must count exactly the 7 moved genes" =
            grepl("7 genes moved >= 2x relative to the typical gene", r$log))
fp <- fread(file.path(r$out, "focus_profile.csv"))
gap <- fp[gene %in% focus_markers, mean(log2_anchored_vs_unanchored)] -
  fp[!gene %in% focus_markers, mean(log2_anchored_vs_unanchored)]
stopifnot("the focus profile's markers must lose 2 log2 against its other genes" =
            abs(gap - MARKER_DROP_LOG2) < 1e-6)
cat("\nsection 1: exact rescale recognised; marker factors down 2 log2, nothing else moved\n")

# --- 2. DE NOVO --------------------------------------------------------------
dn <- fread(file.path(r$out, "denovo_vs_reference.csv"))
stopifnot("w must match Oligodendrocyte" = dn[fit == "unanchored" & cluster == "w", best_ref] == FOCUS)
stopifnot("w carries the programme as fully as the fitted focus" =
            abs(dn[fit == "unanchored" & cluster == "w", focus_programme] - 1) < 0.05)
stopifnot("z must carry MORE of the programme than the weakened focus profile" =
            dn[fit == "anchored" & cluster == "z", focus_programme] > 1.5)
stopifnot("the flat cluster carries little of it" =
            dn[fit == "unanchored" & cluster == "s", focus_programme] < 0.5)
markers_line <- regmatches(r$log, regexpr("marker programme \\([^\n]*\n[^\n]*", r$log))
stopifnot("the marker programme must be the focus's own block" =
            all(vapply(focus_markers, grepl, logical(1), markers_line, fixed = TRUE)))
cat("section 2: w and z are oligodendrocyte-like; z out-carries the weakened profile; s is flat\n")

# --- 3. PINNED ---------------------------------------------------------------
pa <- fread(file.path(r$out, "pinned_argmax.csv"))
o1 <- pa[fit == "unanchored" & pinned_type == FOCUS]
stopifnot("5 of 30 pinned focus cells keep their type as argmax" =
            o1$n_pinned == PINNED_PER_TYPE && o1$n_argmax_same == PINNED_PER_TYPE - 25L)
stopifnot("their likelihood goes to w" = o1$top_argmax_instead == "w" && o1$n_top_instead == 25L)
stopifnot("other pinned types agree with their argmax" =
            all(pa[fit == "unanchored" & pinned_type != FOCUS, pct_same] == 100))
cat("section 3: 25 of 30 pinned oligodendrocytes would pick w on likelihood\n")

# --- 4. SOURCES --------------------------------------------------------------
st <- fread(file.path(r$out, "source_test.csv"))
stopifnot("atlas-specific corrections must be detected" =
            st$p_value <= 0.05 && st$gain_by_atlas > st$null_q95)
stopifnot("the verdict must say so" = grepl("the atlases need different corrections", r$log))
pairs <- fread(file.path(r$out, "source_pairs.csv"))
stopifnot("independent atlas corrections must disagree" = all(pairs$pct_genes_2x_apart > 20))
cat(sprintf("section 4: by-atlas counts flagged (gain %.3f vs null 95th %.3f, p = %.3g)\n",
            st$gain_by_atlas, st$null_q95, st$p_value))

r2 <- run("pooled", "--counts-h5", file.path(tmp, "pooled.h5"), "--n-markers", "7")
st2 <- fread(file.path(r2$out, "source_test.csv"))
stopifnot("one shared correction must NOT be flagged" =
            grepl("no evidence that the atlases need separate corrections", r2$log))
xcheck <- as.numeric(sub(".*r = ([-0-9.]+) over.*", "\\1",
                         regmatches(r2$log, regexpr("cross-check:[^\n]*", r2$log))))
stopifnot("the correction rebuilt from counts must track the fit's own" = xcheck > 0.9)
cat(sprintf("section 4: pooled counts not flagged (p = %.3g); rebuilt correction r = %.3f\n",
            st2$p_value, xcheck))

# --- refusals ----------------------------------------------------------------
wrong_ref <- copy(data.table(gene = genes, ref)); setnames(wrong_ref, "HRCA_t1", "Other_type")
fwrite(wrong_ref, file.path(tmp, "wrong_reference.csv"))
bad <- system2("Rscript", c(SCRIPT, "--fit", paste0("a=", file.path(tmp, "fit1.rds")),
                            "--reference", file.path(tmp, "wrong_reference.csv"),
                            "--focus", FOCUS, "--output-dir", file.path(tmp, "bad")),
               stdout = TRUE, stderr = TRUE)
stopifnot("a reference that does not match the fit must be refused" =
            !is.null(attr(bad, "status")) && any(grepl("is --reference the panel", bad)))
dup <- system2("Rscript", c(SCRIPT, "--fit", paste0("a=", file.path(tmp, "fit1.rds")),
                            "--fit", paste0("a=", file.path(tmp, "fit2.rds")),
                            "--reference", file.path(tmp, "reference.csv"),
                            "--focus", FOCUS, "--output-dir", file.path(tmp, "dup")),
               stdout = TRUE, stderr = TRUE)
stopifnot("duplicate labels must be refused" =
            !is.null(attr(dup, "status")) && any(grepl("must be unique", dup)))
cat("refusals: mismatched reference and duplicate labels\n")

unlink(tmp, recursive = TRUE)
cat("all tests passed\n")

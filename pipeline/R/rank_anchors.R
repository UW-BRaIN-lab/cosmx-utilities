#!/usr/bin/env Rscript
# Build an explicit anchor list for insitutype(), one chosen by RANK rather than by threshold.
#
# `insitutype()` takes an `anchors` argument and we have always passed NULL, which makes
# updateReferenceProfiles() derive its own through find_anchor_cells(): an absolute cosine bar
# (`min_anchor_cosine`, default 0.3) and a scaled likelihood ratio against the runner-up
# (`min_anchor_llr`, 0.03 as insitutype() passes it). On the retina refit that left 16 of 36
# types with no pinned cell, and 77b showed no threshold fixes it:
#
#   cosine >= 0.30   5.6% of cells reach it for their own best type -- nine types get nothing
#   cosine >= 0.10   77.9% reach it, and HRCA_astrocyte is the argmax for 22 of 36 types
#
# The bar that still discriminates admits almost no cells; the bar that admits cells no longer
# discriminates. So this does not pick a bar. For each reference type it takes the cells that
# type wins outright -- the ones where it is the argmax over every reference profile, so the
# pools are disjoint by construction -- and keeps the top `--n-cells` of them by cosine. Every
# type that has any pool at all gets calibrated from its own best evidence, and a collinear
# pair calibrates BOTH arms instead of one taking all.
#
# What this costs, stated plainly: the last line of insitutype() is
#     out$clust[!is.na(anchors)] <- anchors[names(out$clust[!is.na(anchors)])]
# a hard overwrite that ignores the likelihoods. Every cell in this list is therefore a
# GUARANTEED label for its type, not a candidate -- including for a type the tissue may not
# contain. The report below prints that total, and `--min-anchors` refuses to calibrate a type
# whose pool is too thin to mean anything (InSituType's own insufficient_anchors_thresh is 20).
#
# Terminology: this writes InSituType's PINNED CELLS, not the anchor cohort and not the mural
# types -- see CLAUDE.md. The argument it feeds is spelled `anchors`.
#
# Usage:
#   rank_anchors.R --input insitutype_input.h5 --reference retina_refit_panel.csv \
#       [--keep-genes kept_genes.txt] [--n-cells 500] [--min-cosine 0.1] \
#       [--depth-floor 100] [--min-anchors 25] --output-csv anchors.csv

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
R_DIR <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(R_DIR, "read_anchor_h5.R"))
source(file.path(R_DIR, "reference_cosine.R"))

`%||%` <- function(a, b) if (is.null(a)) b else a

parse_args <- function(args) {
  out <- list(); i <- 1
  while (i <= length(args)) {
    a <- args[[i]]
    if (!startsWith(a, "--")) stop(sprintf("unexpected argument: %s", a))
    key <- sub("^--", "", a)
    if (grepl("=", key)) { kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[[1]]]] <- kv[[2]]; i <- i + 1
    } else { out[[key]] <- args[[i + 1]]; i <- i + 2 }
  }
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
stopifnot("--input is required" = !is.null(opt$input))
stopifnot("--reference is required" = !is.null(opt$reference))
stopifnot("--output-csv is required" = !is.null(opt[["output-csv"]]))
n_cells     <- as.integer(opt[["n-cells"]] %||% 500)
min_cosine  <- as.numeric(opt[["min-cosine"]] %||% 0.1)
depth_floor <- as.numeric(opt[["depth-floor"]] %||% 100)
min_anchors <- as.integer(opt[["min-anchors"]] %||% 25)
max_cells   <- if (is.null(opt[["max-cells"]])) NULL else as.integer(opt[["max-cells"]])
seed        <- as.integer(opt$seed %||% 0)

dat <- read_anchor_h5(opt$input, max_cells = max_cells, seed = seed)
x <- dat$x

ref_dt <- data.table::fread(opt$reference)
ref <- as.matrix(ref_dt[, -1L])
rownames(ref) <- as.character(ref_dt[[1]])
storage.mode(ref) <- "double"
cat(sprintf("reference: %d genes x %d cell types\n", nrow(ref), ncol(ref)))

# The gene space must be the one the FIT will use, or the ranking is of a different quantity
# than the one insitutype() goes on to score with.
if (!is.null(opt[["keep-genes"]])) {
  keep <- intersect(readLines(opt[["keep-genes"]]), colnames(x))
  stopifnot("no --keep-genes overlap the panel" = length(keep) > 0)
  cat(sprintf("gene pruning: panel %d -> %d genes\n", ncol(x), length(keep)))
  x <- x[, keep, drop = FALSE]
}
shared <- intersect(colnames(x), rownames(ref))
stopifnot("counts and reference share no genes" = length(shared) > 0)
cat(sprintf("shared genes: %d of %d panel, %d of %d reference\n",
            length(shared), ncol(x), length(shared), nrow(ref)))
x <- x[, shared, drop = FALSE]
ref <- ref[shared, , drop = FALSE]

depth <- Matrix::rowSums(x)
cos <- cosine_cells_to_profiles(x, ref)
types <- colnames(ref)
best_idx <- max.col(cos, ties.method = "first")
best_type <- types[best_idx]
best_cos <- cos[cbind(seq_len(nrow(cos)), best_idx)]
best_type[is.na(best_cos)] <- NA_character_

eligible <- !is.na(best_cos) & best_cos >= min_cosine & depth >= depth_floor
cat(sprintf("cells: %d   eligible (cosine >= %.2f, depth >= %g): %d (%.1f%%)\n",
            nrow(x), min_cosine, depth_floor, sum(eligible),
            100 * sum(eligible) / nrow(x)))

# --- rank within each type's own pool -----------------------------------------
pool <- data.table(cell_id = rownames(x), type = best_type,
                   cosine = as.numeric(best_cos), depth = as.numeric(depth))[eligible]
setorder(pool, type, -cosine)
chosen <- pool[, head(.SD, n_cells), by = type]

per_type <- pool[, .(pool_size = .N), by = type]
sel <- chosen[, .(n_anchors = .N, median_cosine = stats::median(cosine),
                  min_cosine_used = min(cosine), median_depth = stats::median(depth)),
              by = type]
report <- merge(data.table(type = types), merge(per_type, sel, by = "type", all = TRUE),
                by = "type", all.x = TRUE)
report[is.na(pool_size), pool_size := 0L]
report[is.na(n_anchors), n_anchors := 0L]

# A pool too thin to calibrate anything is worse than no pool: it pins a handful of cells to a
# profile and declares it platform-corrected. Refuse those rather than quietly anchoring them.
thin <- report[n_anchors > 0 & n_anchors < min_anchors, type]
if (length(thin)) {
  chosen <- chosen[!type %in% thin]
  report[type %in% thin, n_anchors := 0L]
}
report[, capped := pool_size > n_cells]
setorder(report, n_anchors, -pool_size)

cat("\n================ anchors per reference type ================\n")
print(report[, .(type, pool_size, n_anchors, capped,
                 med_cos = round(median_cosine, 4),
                 min_cos = round(min_cosine_used, 4),
                 med_depth = round(median_depth))], nrows = 100)

n_none <- report[n_anchors == 0L, .N]
cat(sprintf("\n%d of %d types will be calibrated; %d get no anchors.\n",
            report[n_anchors > 0L, .N], length(types), n_none))
if (length(thin)) {
  cat(sprintf("%d had a pool under --min-anchors %d and were REFUSED rather than anchored on\n",
              length(thin), min_anchors))
  cat(sprintf("too little evidence: %s\n", paste(thin, collapse = ", ")))
}
if (n_none) {
  cat("A type with no anchors is left exactly as it is today -- uncalibrated, and still able\n")
  cat("to win cells on an uncorrected profile. Merging or dropping it is the remaining move.\n")
}

cat(sprintf("\n%d cells (%.2f%% of the cohort) are in this list. insitutype() OVERWRITES the\n",
            nrow(chosen), 100 * nrow(chosen) / nrow(x)))
cat("label of every one of them with its anchor type, ignoring the likelihoods, so this is a\n")
cat("count of guaranteed calls -- check it against the per-type counts the fit returns.\n")

fwrite(chosen[, .(cell_id, anchor_type = type, cosine, depth)], opt[["output-csv"]])
cat(sprintf("\nWrote %s\n", opt[["output-csv"]]))
if (!is.null(opt[["report-csv"]])) {
  fwrite(report, opt[["report-csv"]], na = "NA")
  cat(sprintf("Wrote %s\n", opt[["report-csv"]]))
}

#!/usr/bin/env Rscript
# Export one insitutype() fit as a flat per-cell table: label, pinned type, posterior.
#
# The fit's RDS is an R list (clust, prob, anchors, logliks, profiles) that Python cannot read
# reliably, and comparing two fits needs them side by side with Region from the AnnData. This
# writes the three per-cell facts a comparison needs and nothing else, so compare_fits.py can
# do the rest without R.
#
# `pinned_type` is the column that keeps comparisons honest. insitutype() overwrites the label
# of EVERY anchor cell -- the ones it derives itself under anchors = NULL as well as a list we
# supply -- so a pinned cell's label is a guarantee, not a likelihood call. Counting earned
# calls means subtracting these from every fit, the baseline included; forgetting that for
# the unanchored fit once inverted a verdict on this project.
#
# Usage:
#   Rscript pipeline/R/export_fit_labels.R --rds insitutype_result.rds --out labels.csv
#
# Output columns: cell_id, label, pinned_type (empty when not pinned), prob (empty if the fit
# carries no $prob).

suppressPackageStartupMessages(library(data.table))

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
stopifnot("--rds is required" = !is.null(opt$rds))
out_csv <- opt$out %||% "fit_labels.csv"

res <- readRDS(opt$rds)
clust <- res$clust
stopifnot("the fit has no $clust" = !is.null(clust))
stopifnot("$clust is unnamed, so no cell can be identified" = !is.null(names(clust)))
cell_id <- names(clust)

pinned <- rep(NA_character_, length(cell_id))
if (!is.null(res$anchors)) {
  anchors <- res$anchors
  stopifnot("$anchors is unnamed, so its cells cannot be matched" = !is.null(names(anchors)))
  hit <- match(cell_id, names(anchors))
  pinned <- as.character(anchors[hit])
} else {
  message("NOTE: this fit carries no $anchors, so no cell is marked pinned. Every insitutype() ",
          "fit with update_reference_profiles = TRUE should carry them; if this one does not, ",
          "its earned-call count is an overestimate.")
}

prob <- rep(NA_real_, length(cell_id))
if (!is.null(res$prob) && !is.null(names(res$prob))) {
  prob <- as.numeric(res$prob[cell_id])
}

dt <- data.table(cell_id = cell_id, label = as.character(clust),
                 pinned_type = pinned, prob = prob)

# The overwrite guarantees this. If it fails, either the fit was post-processed or the anchors
# vector does not describe these labels, and every earned-call count built on it is wrong.
mismatch <- dt[!is.na(pinned_type) & label != pinned_type, .N]
if (mismatch > 0) {
  stop(sprintf("%d pinned cells carry a label other than their pinned type -- the overwrite ",
               "insitutype() applies did not happen, so pinned and earned cannot be separated",
               mismatch))
}

n_pinned <- dt[!is.na(pinned_type), .N]
cat(sprintf("%s: %d cells, %d pinned (%.2f%%) over %d types, %d labels\n",
            basename(opt$rds), nrow(dt), n_pinned, 100 * n_pinned / nrow(dt),
            uniqueN(dt[!is.na(pinned_type), pinned_type]), uniqueN(dt$label)))
fwrite(dt, out_csv, na = "")
cat(sprintf("wrote %s\n", out_csv))

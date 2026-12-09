#!/usr/bin/env Rscript
# Geometric-sketch bins ("plaids") for the anchor-cohort geosketch test, using InSituType's own
# geoSketch_get_plaid() — the same binning insitutype() applies before drawing its phase subsets.
#
# insitutype() builds the plaids ONCE, with N = its smallest subsample (n_benchmark_cells = 10000 by
# default), then draws every subset from those plaids with probability 1 / plaid size
# (geoSketch_sample_from_plaids). Coarse plaids relative to the draw are what let a small population
# that fills its own plaid be kept whole. This script does the binning step only; the weighted draw is
# done in Python (insitutype_geosketch.py), because R's sample(prob=, replace=FALSE) scales with
# cells x draws and takes hours at 7.5M -> 2.5M. The draw there has the same distribution.
#
# geoSketch_get_plaid rescales each feature to [0, 1] and splits every axis into equal bins, starting
# at 3 per axis and refining until at least (1 - alpha) * N plaids are occupied. It cannot get coarser
# than 3 bins per axis, so with many features the plaids can come out far more numerous (and smaller)
# than N; the summary printed below ("cells per plaid") says how far the sketch is from random sampling
# (1 cell per plaid = random). Fewer features (--n-pcs) give coarser plaids.
#
# Usage:
#   Rscript pipeline/R/geosketch_plaids.R <embedding.h5> <plaids.csv> [n_plaids=10000] [n_pcs=20]
#
# <embedding.h5> holds /cell_id and /embedding (cells x dims, either stored orientation), as written
# by pipeline/python/export_embedding.py. <plaids.csv> gets one row per cell: cell_id, plaid (integer).
#
# GEOSKETCH_R_SOURCE, if set, is an R file defining geoSketch_get_plaid() to use instead of the
# installed InSituType (for tests on machines without InSituType).

suppressPackageStartupMessages({
  library(data.table)
  library(hdf5r)
})

DEFAULT_N_PLAIDS <- 10000L   # insitutype()'s n_benchmark_cells default, its smallest subsample
DEFAULT_N_PCS <- 20L         # the number of PCs InSituType's own prepDataForSketching() uses

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: geosketch_plaids.R <embedding.h5> <plaids.csv> [n_plaids] [n_pcs]")
embedding_h5 <- args[[1]]
output_csv <- args[[2]]
n_plaids <- if (length(args) > 2) as.integer(args[[3]]) else DEFAULT_N_PLAIDS
n_pcs <- if (length(args) > 3) as.integer(args[[4]]) else DEFAULT_N_PCS

source_override <- Sys.getenv("GEOSKETCH_R_SOURCE", "")
if (nzchar(source_override)) {
  source(source_override)
  get_plaid <- geoSketch_get_plaid
  message("geoSketch_get_plaid from ", source_override)
} else {
  get_plaid <- InSituType::geoSketch_get_plaid
  message("geoSketch_get_plaid from InSituType ", as.character(utils::packageVersion("InSituType")))
}

f <- H5File$new(embedding_h5, mode = "r")
cell_id <- f[["cell_id"]][]
embedding <- f[["embedding"]][, ]
f$close_all()
# hdf5r reverses the stored dimension order; orient by the cell count.
if (nrow(embedding) != length(cell_id)) embedding <- t(embedding)
stopifnot("embedding rows do not match cell_id" = nrow(embedding) == length(cell_id))
n_pcs <- min(n_pcs, ncol(embedding))
embedding <- embedding[, seq_len(n_pcs), drop = FALSE]
rownames(embedding) <- cell_id
message(sprintf("%s: binning %d cells on %d PCs, target %d plaids",
                Sys.time(), nrow(embedding), n_pcs, n_plaids))

plaid <- get_plaid(X = embedding, N = n_plaids)
plaid_id <- match(plaid, unique(plaid))
sizes <- tabulate(plaid_id)
message(sprintf("%s: %d plaids; cells per plaid median %g, mean %.2f, max %d; %.1f%% of cells sit in a plaid of their own",
                Sys.time(), length(sizes), median(sizes), mean(sizes), max(sizes),
                100 * sum(sizes == 1) / length(plaid_id)))

fwrite(data.table(cell_id = cell_id, plaid = plaid_id), output_csv)
message("wrote ", output_csv)

#!/usr/bin/env Rscript
# Shared cosine of every cell against every reference profile.
#
# Used by anchor_supply.R (how many cells could anchor a type) and rank_anchors.R (which
# cells actually do). They must agree exactly or the diagnostic stops describing the builder,
# so the computation lives here rather than in both.
#
# RAW cosine, not log1p: this is the quantity InSituType's `min_anchor_cosine` is a bar on,
# so a number here means the same thing as a number there. 77 and 78 report log1p cosine
# BETWEEN PROFILES, which is a different measurement with a different scale -- do not compare
# a value from one against a value from the other.
#
# Measured on the retina refit, raw cosine between a sparse cell and a dense reference profile
# is small in absolute terms: 5.6% of cells reach 0.30 for their own best type, 77.9% reach
# 0.10. Read a cosine here as a RANKING, not as a fraction of anything.

suppressPackageStartupMessages(library(Matrix))

# x: sparse cells x genes. ref: dense genes x types, same gene order.
# Returns a dense cells x types matrix; NA rows for cells with no counts at all.
cosine_cells_to_profiles <- function(x, ref) {
  stopifnot("x and ref must share the gene axis" = ncol(x) == nrow(ref))
  col_norm <- sqrt(Matrix::colSums(ref * ref))
  col_norm[col_norm == 0] <- NA_real_                # an all-zero profile has no direction
  ref_unit <- sweep(ref, 2L, col_norm, "/")
  ref_unit[is.na(ref_unit)] <- 0
  # Square in the value slot rather than with `x * x`: the sparsity pattern is unchanged, so
  # this avoids materialising a second cohort-sized sparse matrix to take norms from.
  x_sq <- x; x_sq@x <- x_sq@x^2
  cell_norm <- sqrt(Matrix::rowSums(x_sq))
  rm(x_sq)
  cell_norm[cell_norm == 0] <- NA_real_              # an empty cell has no direction either
  as.matrix(x %*% ref_unit) / cell_norm
}

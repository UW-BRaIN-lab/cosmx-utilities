#!/usr/bin/env Rscript
# Reference triage 4: for a type InSituType never calibrated, is there NO cell that could
# have anchored it, or were its cells taken by a collinear neighbour?
#
# 77 says WHICH reference types ended up with zero pinned cells. 78 says those types all sit
# within cosine 0.967 of some neighbour. Neither says whether the failure is supply or
# competition, and the two have opposite fixes:
#
#   no supply      the tissue holds no cell resembling that profile. No threshold and no
#                  explicit anchor list will calibrate it; the type should be merged or
#                  dropped from the reference.
#   competition    cells resembling it exist in quantity, but each one resembles a NEIGHBOUR
#                  marginally more, so updateReferenceProfiles()'s per-cell winner-take-all
#                  assigns the whole pool to the neighbour. insitutype() accepts an explicit
#                  `anchors` argument (we pass NULL and let it derive its own); supplying one
#                  per-type calibrates both arms from their own best cells.
#
# The two columns that separate them, per reference type and per (cosine, depth) floor:
#
#   n_candidates   cells at or above BOTH floors for this type, counted without reference to
#                  any other type -- the supply an explicit anchor list could draw on.
#   n_exclusive    of those, the ones for which this type is also the argmax over all
#                  reference types -- the supply that survives winner-take-all.
#
# n_candidates large with n_exclusive ~ 0 IS competition, and names the neighbour that took
# the pool (`taken_by`). Both ~ 0 is absent supply. Cosine here is the raw (not log1p) cosine
# between a cell's counts and the profile, so a floor means the same thing as InSituType's own
# `min_anchor_cosine`; 77 and 78 report log1p cosine BETWEEN PROFILES, a different quantity.
#
# The depth half of the same run: median counts per assigned cluster, with the share below
# 100. A de novo cluster whose cells sit under ~100 counts is not evidence the reference
# failed -- those cells carry compartment-level information and no more, whatever label wins.
#
# Terminology: InSituType's PINNED CELLS, not the anchor cohort and not the mural types --
# see CLAUDE.md. They are called `anchors` in the fit object and in InSituType's arguments.
#
# Usage:
#   anchor_supply.R --input insitutype_input.h5 --reference retina_refit_panel.csv \
#       [--keep-genes kept_genes.txt] [--result-rds insitutype_result.rds] \
#       [--cosine-floors 0.1,0.2,0.3,0.5] [--depth-floors 0,100,200] [--max-cells 200000] \
#       [--output-csv anchor_supply.csv] [--depth-csv cluster_depth.csv]

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
source(file.path(dirname(sub("--file=", "",
       grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "read_anchor_h5.R"))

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

parse_numbers <- function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])

# Cosine of every cell against every reference profile. Columns of `ref` are unit-normalised
# first, so the product needs dividing only by each cell's own norm. Kept sparse on the left:
# the only dense object is the cells x types result.
cosine_cells_to_profiles <- function(x, ref) {
  col_norm <- sqrt(Matrix::colSums(ref * ref))
  col_norm[col_norm == 0] <- NA_real_                # an all-zero profile has no direction
  ref_unit <- sweep(ref, 2L, col_norm, "/")
  ref_unit[is.na(ref_unit)] <- 0
  # Square in the value slot rather than with `x * x`: the sparsity pattern is unchanged,
  # so this avoids materialising a second cohort-sized sparse matrix to take norms from.
  x_sq <- x; x_sq@x <- x_sq@x^2
  cell_norm <- sqrt(Matrix::rowSums(x_sq))
  rm(x_sq)
  cell_norm[cell_norm == 0] <- NA_real_              # an empty cell has no direction either
  as.matrix(x %*% ref_unit) / cell_norm
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
stopifnot("--input is required" = !is.null(opt$input))
stopifnot("--reference is required" = !is.null(opt$reference))
cosine_floors <- parse_numbers(opt[["cosine-floors"]] %||% "0.1,0.2,0.3,0.5")
depth_floors  <- parse_numbers(opt[["depth-floors"]] %||% "0,100,200")
max_cells <- if (is.null(opt[["max-cells"]])) NULL else as.integer(opt[["max-cells"]])
seed <- as.integer(opt$seed %||% 0)
out_csv <- opt[["output-csv"]]
depth_csv <- opt[["depth-csv"]]

dat <- read_anchor_h5(opt$input, max_cells = max_cells, seed = seed)
x <- dat$x

ref_dt <- data.table::fread(opt$reference)
ref <- as.matrix(ref_dt[, -1L])
rownames(ref) <- as.character(ref_dt[[1]])
storage.mode(ref) <- "double"
cat(sprintf("reference: %d genes x %d cell types\n", nrow(ref), ncol(ref)))

# Match the fit's gene space: the pruned panel first, then the shared genes. Cosine is not
# invariant to the gene set, so measuring on a wider space than the fit used would report a
# supply the fit never saw.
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
cat(sprintf("cells: %d   depth median %.0f, %.1f%% below 100 counts\n",
            nrow(x), stats::median(depth), 100 * mean(depth < 100)))

cos <- cosine_cells_to_profiles(x, ref)
types <- colnames(ref)
best <- types[max.col(cos, ties.method = "first")]
best[is.na(cos[, 1L])] <- NA_character_            # cells with no direction win nothing

# Which types did the fit actually calibrate? Only used to sort the report, so the fit is
# optional -- the supply question stands on its own.
pinned_counts <- integer(0)
clust <- NULL
if (!is.null(opt[["result-rds"]])) {
  res <- readRDS(opt[["result-rds"]])
  clust <- res$clust
  if (!is.null(res$anchors)) {
    pinned_counts <- table(as.character(res$anchors[!is.na(res$anchors)]))
    cat(sprintf("fit: %d pinned cells over %d types\n",
                sum(pinned_counts), length(pinned_counts)))
  } else {
    cat("fit has no $anchors (update_reference_profiles=FALSE) -- no pinning to compare\n")
  }
}

# --- supply table -------------------------------------------------------------
rows <- rbindlist(lapply(cosine_floors, function(cf) {
  rbindlist(lapply(depth_floors, function(df) {
    deep <- depth >= df
    rbindlist(lapply(types, function(t) {
      cand <- which(deep & !is.na(cos[, t]) & cos[, t] >= cf)
      excl <- cand[best[cand] == t]
      # Of the candidates this type LOST, which neighbour took the most? That neighbour is
      # the one a merge would have to absorb, or that an explicit anchor list has to overrule.
      lost <- cand[best[cand] != t]
      taken <- if (length(lost)) names(sort(table(best[lost]), decreasing = TRUE))[1] else NA_character_
      data.table(cosine_floor = cf, depth_floor = df, type = t,
                 n_candidates = length(cand), n_exclusive = length(excl),
                 exclusive_share = if (length(cand)) length(excl) / length(cand) else NA_real_,
                 taken_by = taken,
                 # table() indexing a name it does not hold yields NA, not NULL, so %||%
                 # would let an uncalibrated type report NA instead of the 0 that is true.
                 n_pinned = if (t %in% names(pinned_counts)) as.integer(pinned_counts[[t]]) else 0L)
    }))
  }))
}))

setorder(rows, cosine_floor, depth_floor, n_exclusive, -n_candidates)

cat("\n================ anchor supply per reference type ================\n")
for (cf in cosine_floors) for (df in depth_floors) {
  cat(sprintf("\n-- cosine >= %.2f, depth >= %g ---------------------------------\n", cf, df))
  print(rows[cosine_floor == cf & depth_floor == df,
             .(type, n_pinned, n_candidates, n_exclusive,
               excl_share = round(exclusive_share, 3), taken_by)], nrows = 100)
}

# --- reach, then the verdict, at EVERY cosine floor ---------------------------
# Reported per floor rather than once at the most permissive one. The first run of this
# stage floored at 0.3 and upward, saw nine empty pools and called them absent supply; at
# 0.1 the same nine hold 68k-344k candidates each. A verdict quoted at a single floor hides
# exactly that, so every floor gets its own, and the reach line above it says how much of
# the cohort the floor admits at all.
#
# n_exclusive sums to a count of CELLS, not of type-cell pairs: a cell clearing the floor
# for any type necessarily clears it for its own argmax, so it is counted once, there.
df <- min(depth_floors)
n_cells <- nrow(x)
if (length(pinned_counts)) for (cf in cosine_floors) {
  at <- rows[cosine_floor == cf & depth_floor == df]
  reach <- sum(at$n_exclusive)
  cat(sprintf("\n================ verdict at cosine >= %.2f, depth >= %g ================\n", cf, df))
  cat(sprintf("reach: %d of %d cells (%.1f%%) are within this cosine of their best reference type\n",
              reach, n_cells, 100 * reach / n_cells))
  starved <- at[n_pinned == 0L]
  competition <- starved[n_candidates >= 100 & n_exclusive < 20]
  absent <- starved[n_candidates < 100]
  cat(sprintf("%d uncalibrated type%s.\n", nrow(starved),
              if (nrow(starved) == 1) "" else "s"))
  if (nrow(competition)) {
    cat(sprintf("\n%d lost to COMPETITION at this floor -- the cells clear it, a neighbour\n",
                nrow(competition)))
    cat("takes them. A looser threshold does not help these; an explicit `anchors` argument\n")
    cat("does, because the contest is what they lose, not the bar:\n")
    print(competition[, .(type, n_candidates, n_exclusive, taken_by)], nrows = 100)
  }
  if (nrow(absent)) {
    cat(sprintf("\n%d %s no supply AT THIS FLOOR -- under 100 cells reach it. Whether that is\n",
                nrow(absent), if (nrow(absent) == 1) "has" else "have"))
    cat("a property of the tissue or of the floor is answered by the lower floors below, not\n")
    cat("here: check the same type there before concluding anything about the reference:\n")
    print(absent[, .(type, n_candidates, n_exclusive)], nrows = 100)
  }
  undecided <- nrow(starved) - nrow(competition) - nrow(absent)
  if (undecided > 0) {
    cat(sprintf("\n%d fall between the two (supply present, some exclusive cells, still no\n",
                undecided))
    cat("pinned cells) -- read their rows in the table above.\n")
  }
}

# --- depth per assigned cluster -----------------------------------------------
depth_rows <- NULL
if (!is.null(clust)) {
  common <- intersect(names(clust), rownames(x))
  if (!length(common)) {
    cat("\nthe fit's cells and the input's cells do not overlap -- skipping the depth table\n")
  } else {
    dt <- data.table(cluster = as.character(clust[common]), depth = depth[common])
    depth_rows <- dt[, .(n = .N,
                         median_counts = as.numeric(stats::median(depth)),
                         q25 = as.numeric(stats::quantile(depth, 0.25)),
                         q75 = as.numeric(stats::quantile(depth, 0.75)),
                         pct_below_100 = 100 * mean(depth < 100),
                         pct_below_200 = 100 * mean(depth < 200)),
                     by = cluster]
    depth_rows[, source := ifelse(cluster %in% types, "reference", "denovo")]
    setorder(depth_rows, median_counts)
    cat("\n================ depth per assigned cluster, shallowest first ================\n")
    print(depth_rows[, .(cluster, source, n, median_counts,
                         q25, q75, pct_below_100 = round(pct_below_100, 1))], nrows = 200)
    cat("\nREAD beside the supply table: a de novo cluster whose median sits under ~100 counts\n")
    cat("is depth-limited, and no reference would have named it well. See the <100-count rule.\n")
  }
}

# na = "NA" so `taken_by` round-trips: fread reads an empty field as "", not as missing.
if (!is.null(out_csv)) { fwrite(rows, out_csv, na = "NA"); cat(sprintf("\nWrote %s\n", out_csv)) }
if (!is.null(depth_csv) && !is.null(depth_rows)) {
  fwrite(depth_rows, depth_csv); cat(sprintf("Wrote %s\n", depth_csv))
}

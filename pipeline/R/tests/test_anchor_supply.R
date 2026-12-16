#!/usr/bin/env Rscript
# Test for anchor_supply.R, the supply-vs-competition split.
#
# The fixture is built so the answer is known before the script runs:
#
#   A   a profile the cohort is full of. Wins its own cells.
#   B   A plus a trace of a gene NO cell expresses. Every cell's cosine to B is therefore
#       strictly below its cosine to A, by a hair -- so B has nearly A's candidate pool and
#       NONE of it exclusively. This is the competition case, and it is what every
#       zero-pinned type in the retina refit looks like.
#   C   a distinct profile with its own shallow cells. Wins them outright.
#   D   a profile on genes no cell expresses at all. No supply, nothing to compete for.
#
# A test that only checked "the script produced a table" would pass on a script that assigned
# n_exclusive at random, so the assertions below pin the SPLIT: B competitive, D absent.
#
#   Rscript pipeline/R/tests/test_anchor_supply.R

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(hdf5r)
})

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SCRIPT <- file.path(dirname(dirname(normalizePath(this_file))), "anchor_supply.R")
stopifnot("cannot locate the script under test" = file.exists(SCRIPT))

set.seed(11)
N_GENES <- 60
GENES <- sprintf("GENE%02d", seq_len(N_GENES))
A_GENES <- 1:20          # the cohort's dominant programme
C_GENES <- 21:40         # a distinct, shallow population
DEAD_GENES <- 41:60      # expressed by no cell: B's trace and D's whole profile live here

write_input_h5 <- function(path, counts_gxc, neg) {
  f <- H5File$new(path, mode = "w")
  on.exit(f$close_all(), add = TRUE)
  g <- f$create_group("counts")
  g[["data"]] <- as.double(counts_gxc@x)
  g[["indices"]] <- as.integer(counts_gxc@i)
  g[["indptr"]] <- as.integer(counts_gxc@p)
  g[["shape"]] <- as.integer(dim(counts_gxc))
  f[["genes"]] <- rownames(counts_gxc)
  f[["cell_id"]] <- colnames(counts_gxc)
  f[["neg"]] <- as.double(neg)
  invisible(path)
}

# --- cells --------------------------------------------------------------------
N_A <- 300; N_C <- 150
make_cells <- function(n, gene_idx, depth, prefix) {
  m <- matrix(0, N_GENES, n, dimnames = list(GENES, sprintf("%s_%03d", prefix, seq_len(n))))
  for (j in seq_len(n)) {
    draw <- table(sample(gene_idx, depth, replace = TRUE))
    m[as.integer(names(draw)), j] <- as.numeric(draw)
  }
  m
}
cells_a <- make_cells(N_A, A_GENES, 400, "A")     # deep
cells_c <- make_cells(N_C, C_GENES, 60, "C")      # shallow: under the 100-count floor
dense <- cbind(cells_a, cells_c)
counts_gxc <- as(as(as(dense, "dMatrix"), "generalMatrix"), "CsparseMatrix")
neg <- rep(0.03, ncol(counts_gxc)); names(neg) <- colnames(counts_gxc)

# --- reference ----------------------------------------------------------------
prof_a <- numeric(N_GENES); prof_a[A_GENES] <- 1
prof_b <- prof_a; prof_b[DEAD_GENES[1]] <- 0.25   # the hair that loses every contest
prof_c <- numeric(N_GENES); prof_c[C_GENES] <- 1
prof_d <- numeric(N_GENES); prof_d[DEAD_GENES] <- 1
ref <- data.table(gene = GENES, A = prof_a, B = prof_b, C = prof_c, D = prof_d)

tmp <- file.path(tempdir(), "supply")
dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
h5 <- file.path(tmp, "input.h5"); if (file.exists(h5)) unlink(h5)
write_input_h5(h5, counts_gxc, neg)
ref_csv <- file.path(tmp, "reference.csv"); fwrite(ref, ref_csv)

# A fit in which A and C were calibrated and B and D were not -- the retina refit's shape.
clust <- c(rep("A", N_A), rep("C", N_C)); names(clust) <- colnames(counts_gxc)
anchors <- rep(NA_character_, ncol(counts_gxc)); names(anchors) <- colnames(counts_gxc)
anchors[1:50] <- "A"
anchors[(N_A + 1):(N_A + 20)] <- "C"
rds <- file.path(tmp, "fit.rds")
saveRDS(list(clust = clust, anchors = anchors), rds)

out_csv <- file.path(tmp, "supply.csv"); depth_csv <- file.path(tmp, "depth.csv")
res <- system2("Rscript",
               c(SCRIPT, "--input", h5, "--reference", ref_csv, "--result-rds", rds,
                 "--cosine-floors", "0.3,0.9", "--depth-floors", "0,100",
                 "--output-csv", out_csv, "--depth-csv", depth_csv),
               stdout = TRUE, stderr = TRUE)
if (!file.exists(out_csv)) { cat(paste(res, collapse = "\n"), "\n"); stop("no supply table") }
got <- fread(out_csv)

cat("--- supply at cosine >= 0.3, depth >= 0 ---\n")
print(got[cosine_floor == 0.3 & depth_floor == 0,
          .(type, n_candidates, n_exclusive, taken_by, n_pinned)])

at <- function(t, cf = 0.3, df = 0) got[type == t & cosine_floor == cf & depth_floor == df]

# B is the competition case: it has A's pool and none of it exclusively.
b <- at("B")
stopifnot("B has a candidate pool" = b$n_candidates >= N_A)
stopifnot("B wins none of it" = b$n_exclusive == 0)
stopifnot("B's pool was taken by A" = identical(b$taken_by, "A"))
cat(sprintf("B: %d candidates, %d exclusive, taken by %s\n",
            b$n_candidates, b$n_exclusive, b$taken_by))

# A is the winner of that same pool.
a <- at("A")
stopifnot("A wins its own cells" = a$n_exclusive >= N_A)
stopifnot("A and B see nearly the same pool" = abs(a$n_candidates - b$n_candidates) <= 2)

# D is the no-supply case: nothing resembles it, so there is nothing to compete over.
d <- at("D")
stopifnot("D has no supply" = d$n_candidates == 0)
stopifnot("D has no exclusive cells either" = d$n_exclusive == 0)
stopifnot("D blames nobody" = is.na(d$taken_by))

# An uncalibrated type must report 0 pinned cells, not NA: table() indexing a name it does
# not hold returns NA, and an NA here reads as "unknown" when the answer is "none".
stopifnot("uncalibrated types report 0 pinned, not NA" =
            !anyNA(got$n_pinned) && b$n_pinned == 0L && d$n_pinned == 0L)
stopifnot("calibrated types carry their pinned count" = at("A")$n_pinned == 50L)

# C wins its own cells outright -- a type that is neither starved nor contested.
cc <- at("C")
stopifnot("C wins its own cells" = cc$n_exclusive == N_C)

# The depth floor is applied, and it is applied to the CELLS, not to the types: C's cells are
# all under 100 counts, so C's pool must empty at depth >= 100 while A's survives.
stopifnot("depth floor empties the shallow population" = at("C", 0.3, 100)$n_candidates == 0)
stopifnot("depth floor spares the deep one" = at("A", 0.3, 100)$n_candidates >= N_A)
cat("depth floor removes C's shallow cells and keeps A's deep ones\n")

# The cosine floor bites too: at 0.9 nothing should survive that was not a near-exact match.
stopifnot("a higher cosine floor cannot grow a pool" =
            all(got[cosine_floor == 0.9 & depth_floor == 0]$n_candidates <=
                  got[cosine_floor == 0.3 & depth_floor == 0][
                    match(got[cosine_floor == 0.9 & depth_floor == 0]$type, type)]$n_candidates))

# The verdict block must name B as competition and D as absent, and must not confuse them.
out <- paste(res, collapse = "\n")
stopifnot("verdict names the competition case" = grepl("COMPETITION", out))
stopifnot("verdict names the no-supply case" = grepl("no supply AT THIS FLOOR", out))

# One verdict per cosine floor, not one at the most permissive. Quoting a single floor is
# how the first run on the refit mistook nine floor-limited types for absent supply.
n_verdicts <- length(regmatches(out, gregexpr("verdict at cosine", out))[[1]])
stopifnot("a verdict per cosine floor" = n_verdicts == 2)
stopifnot("each verdict names its own floor" =
            grepl("verdict at cosine >= 0.30", out) && grepl("verdict at cosine >= 0.90", out))

# The reach line must count CELLS, not type-cell pairs: every cell here clears 0.3 for its
# own argmax type, so reach is 450 of 450, not the 750 the candidate columns sum to.
stopifnot("reach counts cells once" = grepl("reach: 450 of 450 cells \\(100.0%\\)", out))
cat("verdict runs per floor, reach counts cells once\n")

# --- depth table --------------------------------------------------------------
dep <- fread(depth_csv)
stopifnot("one row per assigned cluster" = setequal(dep$cluster, c("A", "C")))
stopifnot("C is the shallow one" = dep[cluster == "C"]$median_counts <
            dep[cluster == "A"]$median_counts)
stopifnot("C sits under the 100-count line" = dep[cluster == "C"]$pct_below_100 == 100)
stopifnot("A does not" = dep[cluster == "A"]$pct_below_100 == 0)
stopifnot("both are reference types here" = all(dep$source == "reference"))
cat(sprintf("depth: A median %.0f, C median %.0f (%.0f%% of C below 100)\n",
            dep[cluster == "A"]$median_counts, dep[cluster == "C"]$median_counts,
            dep[cluster == "C"]$pct_below_100))

# --- the fit is optional ------------------------------------------------------
out2 <- file.path(tmp, "supply_nofit.csv")
res2 <- system2("Rscript",
                c(SCRIPT, "--input", h5, "--reference", ref_csv,
                  "--cosine-floors", "0.3", "--depth-floors", "0",
                  "--output-csv", out2), stdout = TRUE, stderr = TRUE)
if (!file.exists(out2)) { cat(paste(res2, collapse = "\n"), "\n"); stop("no table without a fit") }
stopifnot("supply is measurable without a fit" = fread(out2)[type == "B"]$n_exclusive == 0)
cat("runs without --result-rds\n")

cat("all tests passed\n")

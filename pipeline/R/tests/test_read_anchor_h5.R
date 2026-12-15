#!/usr/bin/env Rscript
# Test for read_anchor_h5.R's cell down-sampling.
#
# The reader used to seed with `if (seed != 0L) set.seed(seed)`, so the DEFAULT seed -- the
# one every caller takes -- was the single value that skipped seeding. The subsample then
# depended on the session's starting RNG state, and no run could be reproduced. The damage
# is quiet rather than loud: two stage-73 runs over the same 794,769-cell input measured
# background rates of 0.0327 and 0.0326 and produced gene sets that were not nested, which
# looks like a pipeline inconsistency and is really just an unseeded draw.
#
# So the first assertion is the one that matters: the DEFAULT must be reproducible.
#
#   Rscript pipeline/R/tests/test_read_anchor_h5.R

suppressPackageStartupMessages({
  library(Matrix)
  library(hdf5r)
})

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SRC <- file.path(dirname(dirname(normalizePath(this_file))), "read_anchor_h5.R")
stopifnot("cannot locate the script under test" = file.exists(SRC))
source(SRC)

set.seed(1)
N_GENES <- 12
N_CELLS <- 400
MAX_CELLS <- 100          # forces the down-sample path
counts <- matrix(rpois(N_GENES * N_CELLS, 2), N_GENES, N_CELLS,
                 dimnames = list(sprintf("G%02d", seq_len(N_GENES)),
                                 sprintf("CELL_%03d", seq_len(N_CELLS))))
neg <- runif(N_CELLS, 0.01, 0.09)

tmp <- tempfile("readh5"); dir.create(tmp)
h5 <- file.path(tmp, "input.h5")
f <- H5File$new(h5, mode = "w")
sp <- as(as(counts, "dgCMatrix"), "generalMatrix")
g <- f$create_group("counts")
g[["data"]] <- as.double(sp@x); g[["indices"]] <- as.integer(sp@i)
g[["indptr"]] <- as.integer(sp@p); g[["shape"]] <- as.integer(dim(sp))
f[["genes"]] <- rownames(sp); f[["cell_id"]] <- colnames(sp)
f[["neg"]] <- as.double(neg)
f$close_all()

read_quietly <- function(...) suppressMessages(read_anchor_h5(h5, ...))

# --- 1. the DEFAULT seed is reproducible, from different RNG states ------------
set.seed(99);   a <- read_quietly(max_cells = MAX_CELLS)
set.seed(12345); b <- read_quietly(max_cells = MAX_CELLS)
invisible(runif(7))   # advance the RNG: the default must not depend on where it is
c3 <- read_quietly(max_cells = MAX_CELLS)
stopifnot("the default seed must give the same cells every time" =
            identical(a$cell_id, b$cell_id) && identical(a$cell_id, c3$cell_id))
stopifnot("the down-sample must honour max_cells" = length(a$cell_id) == MAX_CELLS)
cat(sprintf("default seed reproducible across RNG states: %d cells\n", length(a$cell_id)))

# --- 2. neg stays aligned to the cells that were kept -------------------------
expected_neg <- neg[match(a$cell_id, colnames(counts))]
stopifnot("neg must be subset in step with the cells" =
            isTRUE(all.equal(unname(a$neg), unname(expected_neg))))
stopifnot("counts must be subset in step with the cells" =
            identical(rownames(a$x), a$cell_id))
stopifnot("a kept cell's counts must survive the transpose unchanged" =
            identical(as.numeric(a$x[1, ]), as.numeric(counts[, a$cell_id[1]])))
cat("neg and counts stay aligned to the kept cells\n")

# --- 3. a different seed still gives a different subsample --------------------
d <- read_quietly(max_cells = MAX_CELLS, seed = 42L)
stopifnot("a non-default seed must still change the draw" =
            !identical(a$cell_id, d$cell_id))
set.seed(5); d2 <- read_quietly(max_cells = MAX_CELLS, seed = 42L)
stopifnot("a non-default seed must also be reproducible" =
            identical(d$cell_id, d2$cell_id))
cat("seed 42 differs from the default and is itself reproducible\n")

# --- 4. no down-sample when max_cells covers the cohort -----------------------
full <- read_quietly(max_cells = N_CELLS * 2)
stopifnot("max_cells above the cohort must keep every cell in order" =
            identical(full$cell_id, colnames(counts)))
cat("max_cells above the cohort keeps every cell\n")

unlink(tmp, recursive = TRUE)
cat("all tests passed\n")

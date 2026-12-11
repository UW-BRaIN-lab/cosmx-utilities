#!/usr/bin/env Rscript
# Tests for read_genefreq.R -- the stage-3b gene-frequency reader.
#
# Each case writes /genefreq/matrix the way stage 3a does (genes x batches, C order) and
# checks the reader returns the same genes x batches matrix:
#
#   ONE BATCH      a single-patient run (7706-A7): hdf5r drops the matrix to a vector,
#                  which stopped stage 3b before this reader existed.
#   SEVERAL        the usual multi-patient run: transposed back from batches x genes.
#   MISMATCH       a matrix whose gene count disagrees with /genes must stop, not pass.
#
# Run:  Rscript pipeline/R/tests/test_read_genefreq.R

suppressPackageStartupMessages({ library(hdf5r) })

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
HELPER <- file.path(dirname(dirname(normalizePath(this_file))), "read_genefreq.R")
stopifnot("cannot locate the helper under test" = file.exists(HELPER))
source(HELPER)

GENES <- c("EGFR", "SOX2", "GFAP", "OLIG2", "PTPRC")

write_genefreq <- function(path, genefreq, batches) {
  f <- H5File$new(path, mode = "w")
  f$create_group("genefreq")
  # hdf5r writes R's column-major dims reversed, so writing t(genes x batches) produces the
  # same on-disk (genes, batches) dataset h5py writes from 3a.
  f[["genefreq/matrix"]] <- t(genefreq)
  f[["genefreq/batch"]] <- batches
  f$close_all()
}

read_back <- function(genefreq, batches, genes = GENES) {
  path <- tempfile(fileext = ".h5")
  on.exit(unlink(path))
  write_genefreq(path, genefreq, batches)
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all(), add = TRUE, after = FALSE)
  read_genefreq(f, genes)
}

expected <- function(n_batch) {
  m <- matrix(seq_len(length(GENES) * n_batch) / 100, nrow = length(GENES))
  batches <- sprintf("donor%d", seq_len(n_batch))
  list(m = m, batches = batches)
}

check <- function(name, ok) {
  cat(sprintf("%-4s %s\n", if (ok) "ok" else "FAIL", name))
  if (!ok) quit(status = 1)
}

one <- expected(1)
got <- read_back(one$m, one$batches)
print(got)
check("one batch is read as a genes x 1 matrix",
      identical(dim(got), c(length(GENES), 1L)) &&
        identical(dimnames(got), list(GENES, one$batches)) &&
        isTRUE(all.equal(unname(got[, 1]), one$m[, 1])))

several <- expected(3)
got <- read_back(several$m, several$batches)
print(got)
check("several batches are transposed back to genes x batches",
      identical(dim(got), c(length(GENES), 3L)) &&
        identical(colnames(got), several$batches) &&
        isTRUE(all.equal(unname(got), several$m)))

mismatch <- tryCatch(read_back(one$m, one$batches, genes = GENES[-1]),
                     error = function(e) conditionMessage(e))
cat("mismatch error:", mismatch, "\n")
check("a gene-count mismatch stops", is.character(mismatch) && grepl("does not match", mismatch))

cat("all tests passed\n")

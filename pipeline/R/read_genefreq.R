#!/usr/bin/env Rscript
# Reader for the per-batch gene-frequency matrix that stage 3a writes into the stage-3b
# PCA input (/genefreq/matrix, /genefreq/batch). Lives in its own file so it can be
# tested without scPearsonPCA.
#
# h5py writes the matrix genes x batches in C order; hdf5r reverses the dimensions, so
# it arrives batches x genes. With ONE batch, hdf5r's `[, ]` also drops the length-1
# dimension and returns a plain vector; the orientation check then had no nrow() and
# stopped stage 3b on single-patient runs. read_genefreq() always returns a
# genes x batches matrix with dimnames.

read_genefreq <- function(f, genes) {
  genefreq <- f[["genefreq/matrix"]][, ]
  batches <- f[["genefreq/batch"]][]

  if (is.null(dim(genefreq))) {
    stopifnot("one-batch genefreq vector does not match the genes" =
                length(batches) == 1L && length(genefreq) == length(genes))
    genefreq <- matrix(genefreq, ncol = 1L)
  } else if (nrow(genefreq) == length(batches) && ncol(genefreq) == length(genes)) {
    genefreq <- t(genefreq)
  }
  stopifnot("genefreq matrix shape does not match genes x batches" =
              nrow(genefreq) == length(genes) && ncol(genefreq) == length(batches))
  dimnames(genefreq) <- list(genes, batches)
  genefreq
}

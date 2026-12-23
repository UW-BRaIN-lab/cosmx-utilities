#!/usr/bin/env Rscript
# Test for select_informative_genes.R, covering --min-detection.
#
# The fixture is built around the gene class the flag exists to remove: SUBSTANTIAL in a
# reference profile, but BACKGROUND-DOMINATED in our cells. The original union keeps those
# on criterion 2 alone, and downstream they deflate every cosine -- real mass in the
# profile's norm, near-noise in the dot product -- which is how a 36-type reference ended
# up calibrating on 20. So the test pins three things:
#
#   1. the default (--min-detection 0) is byte-identical to the ungated union, because a
#      flag that silently changes existing behaviour would invalidate every earlier run;
#   2. a gate below --bg-mult removes exactly the background-dominated crit2 genes and
#      KEEPS the ones crit1 rejects but that are genuinely detected -- the whole point is
#      to keep reference-informative genes, just not the buried ones;
#   3. a gate at or above --bg-mult collapses the union to crit1 and says so, since that
#      silently discards criterion 2 altogether.
#
#   Rscript pipeline/R/tests/test_select_informative_genes.R

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(hdf5r)
})

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SCRIPT <- file.path(dirname(dirname(normalizePath(this_file))), "select_informative_genes.R")
stopifnot("cannot locate the script under test" = file.exists(SCRIPT))

set.seed(7)
N_CELLS <- 200
BG <- 0.05            # per-cell background rate; crit1 bar at --bg-mult 3 is 0.15
BG_MULT <- 3

# Four gene classes, named for what each one tests.
LOUD      <- sprintf("LOUD%02d", 1:20)   # crit1: well above background here
BURIED    <- sprintf("BURY%02d", 1:40)   # crit2 only, ~1.2x background -> the flag's target
FAINT     <- sprintf("FAINT%02d", 1:20)  # crit2 only, ~2.4x background -> must SURVIVE a 2x gate
QUIET     <- sprintf("QUIET%02d", 1:20)  # below the reference cut and barely detected -> dropped
GENES <- c(LOUD, BURIED, FAINT, QUIET)
N_GENES <- length(GENES)

# Per-gene mean counts, chosen relative to BG so each class lands where the name says.
gene_mean <- c(setNames(rep(2.0,       length(LOUD)),   LOUD),
               setNames(rep(1.2 * BG,  length(BURIED)), BURIED),
               setNames(rep(2.4 * BG,  length(FAINT)),  FAINT),
               setNames(rep(1.1 * BG,  length(QUIET)),  QUIET))

# Counts are deterministic per gene, so the measured mean equals gene_mean exactly and the
# thresholds in the assertions below are not at the mercy of a random draw.
counts <- matrix(0, N_GENES, N_CELLS, dimnames = list(GENES, sprintf("CELL_%03d", 1:N_CELLS)))
for (g in GENES) {
  total <- round(gene_mean[[g]] * N_CELLS)
  if (total > 0) {
    per <- rep(floor(total / N_CELLS), N_CELLS)
    rem <- total - sum(per)
    if (rem > 0) per[seq_len(rem)] <- per[seq_len(rem)] + 1
    counts[g, ] <- per
  }
}
stopifnot("fixture means must be exact" =
            all(abs(rowMeans(counts) - gene_mean[GENES]) < 1e-9))

# Reference: LOUD, BURIED and FAINT are all substantial in at least one type; QUIET is not.
# With --ref-quantile 0.5 the cut is the median of ref_max, so QUIET must sit below it.
REF_TYPES <- c("TypeA", "TypeB")
ref <- matrix(0.1, N_GENES, length(REF_TYPES), dimnames = list(GENES, REF_TYPES))
ref[c(LOUD, BURIED, FAINT), "TypeA"] <- 50
stopifnot("QUIET must be the only class under the reference cut" =
            length(QUIET) < N_GENES / 2)

tmp <- tempfile("geneselect"); dir.create(tmp)
h5 <- file.path(tmp, "input.h5")
f <- H5File$new(h5, mode = "w")
sp <- as(as(counts, "dgCMatrix"), "generalMatrix")
g <- f$create_group("counts")
g[["data"]] <- as.double(sp@x); g[["indices"]] <- as.integer(sp@i)
g[["indptr"]] <- as.integer(sp@p); g[["shape"]] <- as.integer(dim(sp))
f[["genes"]] <- rownames(sp); f[["cell_id"]] <- colnames(sp)
f[["neg"]] <- as.double(rep(BG, N_CELLS))
f$close_all()

ref_csv <- file.path(tmp, "reference.csv")
fwrite(data.table(gene = GENES, as.data.table(ref)), ref_csv)

run <- function(subdir, ...) {
  out <- file.path(tmp, subdir)
  res <- system2("Rscript", c(SCRIPT, "--input", h5, "--reference", ref_csv,
                              "--out-dir", out, "--bg-mult", BG_MULT,
                              "--ref-quantile", "0.5", ...),
                 stdout = TRUE, stderr = TRUE)
  stopifnot("script failed" = is.null(attr(res, "status")))
  list(log = paste(res, collapse = "\n"),
       kept = readLines(file.path(out, "kept_genes.txt")),
       report = fread(file.path(out, "gene_selection.csv")))
}

# --- 1. default is the original union, unchanged ------------------------------
base <- run("default")
gated0 <- run("explicit_zero", "--min-detection", "0")
stopifnot("--min-detection 0 must equal the default exactly" =
            identical(sort(base$kept), sort(gated0$kept)))
stopifnot("default must keep LOUD + BURIED + FAINT" =
            setequal(base$kept, c(LOUD, BURIED, FAINT)))
stopifnot("default must drop QUIET" = !any(QUIET %in% base$kept))
cat(sprintf("default union: %d genes (LOUD %d + BURIED %d + FAINT %d)\n",
            length(base$kept), length(LOUD), length(BURIED), length(FAINT)))

# --- 2. a gate below bg-mult removes BURIED and keeps FAINT -------------------
gated <- run("twox", "--min-detection", "2")
stopifnot("a 2x gate must drop the background-dominated crit2 genes" =
            !any(BURIED %in% gated$kept))
stopifnot("a 2x gate must KEEP the detected crit2 genes" = all(FAINT %in% gated$kept))
stopifnot("a 2x gate must not touch crit1" = all(LOUD %in% gated$kept))
stopifnot("a 2x gate must still drop QUIET" = !any(QUIET %in% gated$kept))
stopifnot("the gated genes must be reported as ref_informative but not detected" =
            all(gated$report[gene %in% BURIED, ref_informative & !detected]))
stopifnot("the summary must count what the gate removed" =
            grepl(sprintf("%d dropped by --min-detection", length(BURIED)), gated$log))
cat(sprintf("2x gate: %d genes; dropped %d BURIED, kept %d FAINT\n",
            length(gated$kept), length(BURIED), sum(FAINT %in% gated$kept)))

# --- 3. a gate at bg-mult collapses the union to crit1, and warns -------------
collapsed <- run("at_bgmult", "--min-detection", BG_MULT)
stopifnot("at --bg-mult the union must be crit1 alone" =
            setequal(collapsed$kept, LOUD))
stopifnot("collapsing the union must warn" =
            grepl("union is crit1 alone", collapsed$log))
cat(sprintf("gate at bg-mult: %d genes, crit1 only, warned\n", length(collapsed$kept)))

# --- 4. a negative gate is refused --------------------------------------------
bad <- system2("Rscript", c(SCRIPT, "--input", h5, "--reference", ref_csv,
                            "--out-dir", file.path(tmp, "neg"), "--min-detection", "-1"),
               stdout = TRUE, stderr = TRUE)
stopifnot("a negative --min-detection must be refused" = !is.null(attr(bad, "status")))
cat("negative --min-detection refused\n")

unlink(tmp, recursive = TRUE)
cat("all tests passed\n")

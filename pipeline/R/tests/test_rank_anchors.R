#!/usr/bin/env Rscript
# Test for rank_anchors.R, the explicit anchor list insitutype() consumes.
#
# Every cell in this list has its label OVERWRITTEN by insitutype(), so the properties that
# matter are not "did it write a file" but: the pools are disjoint, the selection is by rank
# and not by order of appearance, the floors are applied to the right axis, and a pool too
# thin to calibrate anything is refused rather than silently used.
#
# Fixture:
#   A   a deep, abundant programme. Pool larger than --n-cells, so it exercises the cap.
#   B   A plus a trace of a gene no cell expresses -- strictly dominated, so it is NEVER any
#       cell's argmax and must get nothing. That is the correct answer, not a bug: a profile
#       no cell anywhere prefers has no evidence to calibrate from.
#   C   a distinct programme whose cells are all below the depth floor.
#   D   a profile on genes nothing expresses.
#   F   a real but tiny population -- a pool under --min-anchors, which must be REFUSED.
#
#   Rscript pipeline/R/tests/test_rank_anchors.R

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(hdf5r)
})

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
R_DIR <- dirname(dirname(normalizePath(this_file)))
SCRIPT <- file.path(R_DIR, "rank_anchors.R")
stopifnot("cannot locate the script under test" = file.exists(SCRIPT))
source(file.path(R_DIR, "reference_cosine.R"))

set.seed(23)
N_GENES <- 60
GENES <- sprintf("GENE%02d", seq_len(N_GENES))
A_GENES <- 1:20; C_GENES <- 21:40; F_GENES <- 41:50; DEAD <- 51:60

write_input_h5 <- function(path, counts_gxc, neg) {
  f <- H5File$new(path, mode = "w"); on.exit(f$close_all(), add = TRUE)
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

make_cells <- function(n, gene_idx, depth, prefix) {
  m <- matrix(0, N_GENES, n, dimnames = list(GENES, sprintf("%s_%03d", prefix, seq_len(n))))
  for (j in seq_len(n)) {
    # Vary the depth a little so the cosine ranking is not a tie across the whole pool.
    d <- depth + sample.int(40, 1) - 20
    draw <- table(sample(gene_idx, d, replace = TRUE))
    m[as.integer(names(draw)), j] <- as.numeric(draw)
  }
  m
}

N_A <- 300; N_C <- 150; N_F <- 10
dense <- cbind(make_cells(N_A, A_GENES, 400, "A"),
               make_cells(N_C, C_GENES, 60, "C"),
               make_cells(N_F, F_GENES, 400, "F"))
counts_gxc <- as(as(as(dense, "dMatrix"), "generalMatrix"), "CsparseMatrix")
neg <- rep(0.03, ncol(counts_gxc)); names(neg) <- colnames(counts_gxc)

prof <- function(idx) { v <- numeric(N_GENES); v[idx] <- 1; v }
prof_b <- prof(A_GENES); prof_b[DEAD[1]] <- 0.25
ref <- data.table(gene = GENES, A = prof(A_GENES), B = prof_b, C = prof(C_GENES),
                  D = prof(DEAD), F = prof(F_GENES))

tmp <- file.path(tempdir(), "rank"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
h5 <- file.path(tmp, "input.h5"); if (file.exists(h5)) unlink(h5)
write_input_h5(h5, counts_gxc, neg)
ref_csv <- file.path(tmp, "reference.csv"); fwrite(ref, ref_csv)

run <- function(outfile, ...) {
  rep_file <- file.path(tmp, sub("[.]csv$", "_report.csv", outfile))
  args <- c(SCRIPT, "--input", h5, "--reference", ref_csv,
            "--output-csv", file.path(tmp, outfile), "--report-csv", rep_file, ...)
  res <- system2("Rscript", args, stdout = TRUE, stderr = TRUE)
  if (!file.exists(file.path(tmp, outfile))) {
    cat(paste(res, collapse = "\n"), "\n"); stop("no anchors written")
  }
  list(out = paste(res, collapse = "\n"), anchors = fread(file.path(tmp, outfile)),
       report = fread(rep_file))
}

# --- strict floors: C below depth, F below min-anchors ------------------------
r1 <- run("anchors1.csv", "--n-cells", "100", "--min-cosine", "0.1",
          "--depth-floor", "100", "--min-anchors", "25")
a1 <- r1$anchors
cat("--- anchors per type (strict) ---\n"); print(a1[, .N, by = anchor_type])

stopifnot("columns" = identical(names(a1), c("cell_id", "anchor_type", "cosine", "depth")))
stopifnot("only A is anchored" = identical(sort(unique(a1$anchor_type)), "A"))
stopifnot("the cap is applied" = nrow(a1) == 100)
stopifnot("no cell is pinned twice" = !any(duplicated(a1$cell_id)))
stopifnot("the depth floor is applied to cells" = all(a1$depth >= 100))
stopifnot("B is strictly dominated and gets nothing" = !"B" %in% a1$anchor_type)
stopifnot("the thin pool is refused, not used" = grepl("REFUSED", r1$out))
stopifnot("the refusal names F" = grepl("min-anchors 25", r1$out))
cat("strict floors: 100 anchors, A only; B dominated, C too shallow, F refused\n")

# --- the selection must be by RANK, not by order ------------------------------
# Recompute the cosine the script used and check the chosen cells really are A's top 100:
# the lowest cosine kept must be at least the highest cosine dropped.
x <- Matrix::t(counts_gxc)
cos <- cosine_cells_to_profiles(x, as.matrix(ref[, -1L]))
colnames(cos) <- names(ref)[-1L]
best <- colnames(cos)[max.col(cos, ties.method = "first")]
a_pool <- rownames(x)[best == "A"]
stopifnot("A should win its own 300 cells" = length(a_pool) == N_A)
kept <- a1$cell_id
dropped <- setdiff(a_pool, kept)
stopifnot("every anchor is from A's own pool" = all(kept %in% a_pool))
stopifnot("selection is by rank" = min(cos[kept, "A"]) >= max(cos[dropped, "A"]))
stopifnot("the reported cosine matches" =
            max(abs(a1$cosine - cos[kept, "A"])) < 1e-9)
cat(sprintf("rank verified: lowest kept cosine %.4f >= highest dropped %.4f\n",
            min(cos[kept, "A"]), max(cos[dropped, "A"])))

# --- relaxed floors: C and F both become anchorable ---------------------------
r2 <- run("anchors2.csv", "--n-cells", "100", "--min-cosine", "0.1",
          "--depth-floor", "0", "--min-anchors", "5")
a2 <- r2$anchors
counts2 <- a2[, .N, by = anchor_type][order(anchor_type)]
cat("--- anchors per type (relaxed) ---\n"); print(counts2)
stopifnot("C is anchorable once the depth floor drops" =
            counts2[anchor_type == "C"]$N == 100)
stopifnot("F is anchorable once min-anchors drops" = counts2[anchor_type == "F"]$N == N_F)
stopifnot("B is still dominated at any floor" = !"B" %in% a2$anchor_type)
stopifnot("D still has nothing" = !"D" %in% a2$anchor_type)
stopifnot("pools stay disjoint" = !any(duplicated(a2$cell_id)))
cat("relaxed floors: C and F anchored, B and D still empty\n")

# --- coherence: how well a type's anchors match EACH OTHER --------------------
# Distinct from med_cos, which is how well they match the reference. Both of A's and C's
# anchors are drawn from one programme, so both are coherent -- but C's cells carry ~60
# counts against A's ~400, and a shallow cell's direction is noisier, so C must come out
# measurably lower. A coherence column that ignored the counts would not show that.
rep2 <- r2$report
stopifnot("coherence is reported" = "coherence" %in% names(rep2))
coh <- function(t) rep2[type == t]$coherence
stopifnot("A's anchors are mutually coherent" = coh("A") > 0.9)
stopifnot("shallow anchors are measurably less coherent" = coh("C") < coh("A"))
stopifnot("unanchored types have no coherence" = is.na(coh("B")) && is.na(coh("D")))
cat(sprintf("coherence: A %.4f (depth ~400) vs C %.4f (depth ~60)\n", coh("A"), coh("C")))

# --- the overwrite cost must be stated ----------------------------------------
stopifnot("the report states the overwrite" = grepl("OVERWRITES", r2$out))
stopifnot("the report counts the guaranteed calls" =
            grepl(sprintf("%d cells \\(", nrow(a2)), r2$out))
cat("report states the label-overwrite cost and its size\n")

cat("all tests passed\n")

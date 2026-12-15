#!/usr/bin/env Rscript
# Union InSituType's OWN pinned cells with our rank-based list, for the types it starved.
#
# WHY THIS EXISTS. Passing `anchors` to insitutype() does not ADD to what it would have
# chosen -- it REPLACES it. updateReferenceProfiles() calls find_anchor_cells() only when
# anchors is NULL, so a list naming all 36 types discards InSituType's own selection for the
# 20 types it was already calibrating.
#
# CORRECTION 2026-12-15. This script was written on the belief that replacement cost the
# retina refit 2,764 earned calls. It did not: that figure forgot that the UNANCHORED fit
# pins its own derived anchors too (12,764 cells), so its earned count is 76,059, not
# 88,823. Measured earned-to-earned, 79b's full replacement GAINED 10,000 calls and this
# union gained 4,617 -- both beat unanchored, and replacement beat union. The one real loss
# is Oligodendrocyte (2,130 -> 211 -> 232 earned), which restoring its native anchors did
# not fix. The mechanism below is still true; the motivating numbers were not. See
# RETINA_TYPING.md, "Three fits compared".
#
# So the fix is a union, not a replacement: keep InSituType's choice wherever it made one,
# and fall back to ours only for the types it dropped. That also changes the question the
# re-fit asks, from "is our anchor rule better than InSituType's" -- which 79b's run
# answered YES on earned calls, 86,059 to this union's 80,676 -- to "does calibrating the
# remaining types help".
#
# WHERE THE NATIVE ANCHORS COME FROM. Not a re-run of find_anchor_cells() and not a
# reimplementation of it: insitutype() stores its derived anchors on the fit, so `$anchors`
# from the unanchored run IS the selection it made, under the real thresholds, on the real
# gene space. Reading it back is exact where recomputing would only be close.
#
# Usage:
#   Rscript pipeline/R/union_anchors.R \
#     --native-rds insitutype_result.rds --fallback anchors.csv --out union_anchors.csv \
#     [--fallback-report anchor_report.csv]   # carries 79b's coherence through to the output
#
# Output: cell_id, anchor_type, source (native|fallback) -- the same two columns
# read_anchors_csv() needs, plus the provenance of each cell.

suppressPackageStartupMessages({ library(data.table) })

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
stopifnot("--native-rds is required" = !is.null(opt[["native-rds"]]))
stopifnot("--fallback is required" = !is.null(opt$fallback))
out_csv <- opt$out %||% "union_anchors.csv"

# --- InSituType's own selection, read off the fit -----------------------------
res <- readRDS(opt[["native-rds"]])
if (is.null(res$anchors)) {
  stop("the fit carries no $anchors: it was run with an explicit anchor list, so there is ",
       "no native selection to union with. Point --native-rds at the UNANCHORED fit.")
}
native_vec <- res$anchors
native <- data.table(cell_id = names(native_vec),
                     anchor_type = as.character(native_vec))[!is.na(anchor_type)]
stopifnot("the fit's anchors are unnamed, so no cell can be identified" =
            !is.null(names(native_vec)) && nrow(native) > 0)
native[, source := "native"]
cat(sprintf("native: %d cells over %d types (from %s)\n",
            nrow(native), uniqueN(native$anchor_type), opt[["native-rds"]]))

# --- our rank-based list ------------------------------------------------------
fallback <- fread(opt$fallback, colClasses = list(character = "cell_id"))
stopifnot("fallback CSV needs cell_id and anchor_type" =
            all(c("cell_id", "anchor_type") %in% names(fallback)))
fallback <- fallback[, .(cell_id = as.character(cell_id),
                         anchor_type = as.character(anchor_type))]
fallback[, source := "fallback"]
cat(sprintf("fallback: %d cells over %d types (from %s)\n",
            nrow(fallback), uniqueN(fallback$anchor_type), opt$fallback))

# --- union, by TYPE ------------------------------------------------------------
# A type InSituType calibrated keeps its own cells entirely. Mixing the two sources within
# one type would be the same mistake in miniature: its selection is a ranked set under its
# own rule, and topping it up with cells that rule rejected is not a stronger calibration.
native_types <- sort(unique(native$anchor_type))
starved <- setdiff(sort(unique(fallback$anchor_type)), native_types)
add <- fallback[anchor_type %in% starved]

# A cell InSituType already pinned to a calibrated type must not be re-pinned to a starved
# one: insitutype() takes one type per cell, and the native claim is the better evidenced.
clash <- add[cell_id %in% native$cell_id]
if (nrow(clash)) {
  cat(sprintf("%d fallback cells are already pinned natively; dropping them from the fallback\n",
              nrow(clash)))
  add <- add[!cell_id %in% native$cell_id]
}

union_dt <- rbindlist(list(native, add), use.names = TRUE)
stopifnot("a cell ended up pinned twice" = !any(duplicated(union_dt$cell_id)))

# --- report --------------------------------------------------------------------
per_type <- union_dt[, .(n = .N), by = .(anchor_type, source)][order(source, -n)]
cat(sprintf("\nstarved types taking the fallback (%d): %s\n", length(starved),
            if (length(starved)) paste(starved, collapse = ", ") else "(none)"))
dropped <- setdiff(native_types, union_dt$anchor_type)
stopifnot("a natively calibrated type vanished from the union" = length(dropped) == 0)

if (!is.null(opt[["fallback-report"]]) && file.exists(opt[["fallback-report"]])) {
  rep <- fread(opt[["fallback-report"]])
  if (all(c("type", "coherence") %in% names(rep))) {
    weak <- rep[type %in% starved & coherence < 0.5][order(coherence)]
    if (nrow(weak)) {
      cat("\nstarved types whose fallback pool is INCOHERENT (<0.50) -- these are the ones\n",
          "that could drag their profile somewhere wrong; check their share after the fit:\n",
          sep = "")
      print(weak[, .(type, coherence)])
    }
  }
}

cat(sprintf("\nunion: %d cells over %d types (%d native + %d fallback)\n",
            nrow(union_dt), uniqueN(union_dt$anchor_type),
            nrow(native), nrow(add)))
cat("\nper type, fallback first:\n")
print(per_type[order(source == "native", -n)])

fwrite(union_dt, out_csv)
cat(sprintf("\nWrote %s\n", out_csv))

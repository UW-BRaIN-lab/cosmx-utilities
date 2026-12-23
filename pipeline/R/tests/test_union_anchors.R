#!/usr/bin/env Rscript
# Test for union_anchors.R.
#
# The fixture encodes the failure that made this script necessary. Passing an explicit anchor
# list REPLACES InSituType's own selection rather than adding to it, so a list covering every
# type strips the calibrated types back to whatever the list holds. On the retina refit that
# cut Oligodendrocyte from ~2000 native anchors to 500 and its earned calls from 4,130 to 211.
#
# So the assertions are about what must NOT change: a natively calibrated type keeps its own
# cells, all of them, and none of the fallback's. The fallback is only ever allowed to reach
# types the native selection missed entirely.
#
#   Rscript pipeline/R/tests/test_union_anchors.R

suppressPackageStartupMessages(library(data.table))

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SCRIPT <- file.path(dirname(dirname(normalizePath(this_file))), "union_anchors.R")
stopifnot("cannot locate the script under test" = file.exists(SCRIPT))

tmp <- tempfile("unionanchors"); dir.create(tmp)

# Native: a type with MANY anchors (the one we previously cut back) and a modest one.
native_cells <- c(sprintf("CELL_N%04d", 1:900), sprintf("CELL_M%04d", 1:120))
native_vec <- c(rep("Oligodendrocyte", 900), rep("Allen_pericyte", 120))
names(native_vec) <- native_cells
# insitutype() stores anchors over EVERY cell, NA where not pinned; the script must cope.
other <- sprintf("CELL_X%04d", 1:500)
full <- c(native_vec, setNames(rep(NA_character_, length(other)), other))
rds <- file.path(tmp, "fit.rds")
saveRDS(list(clust = setNames(rep("x", length(full)), names(full)), anchors = full), rds)

# Fallback: caps BOTH native types at 50 (the bug), plus two types the fit never calibrated.
# One fallback cell deliberately collides with a natively pinned cell.
fallback <- rbindlist(list(
  data.table(cell_id = sprintf("CELL_N%04d", 1:50),   anchor_type = "Oligodendrocyte"),
  data.table(cell_id = sprintf("CELL_M%04d", 1:50),   anchor_type = "Allen_pericyte"),
  data.table(cell_id = sprintf("CELL_S%04d", 1:500),  anchor_type = "Mona_Schwann cell"),
  data.table(cell_id = c("CELL_N0001", sprintf("CELL_C%04d", 1:499)),
             anchor_type = "Cone photoreceptor")))
fb_csv <- file.path(tmp, "anchors.csv"); fwrite(fallback, fb_csv)

report <- data.table(type = c("Mona_Schwann cell", "Cone photoreceptor", "Oligodendrocyte"),
                     coherence = c(0.3213, 0.6566, 0.8204))
rep_csv <- file.path(tmp, "anchor_report.csv"); fwrite(report, rep_csv)

out_csv <- file.path(tmp, "union.csv")
res <- system2("Rscript", c(SCRIPT, "--native-rds", rds, "--fallback", fb_csv,
                            "--out", out_csv, "--fallback-report", rep_csv),
               stdout = TRUE, stderr = TRUE)
stopifnot("script failed" = is.null(attr(res, "status")))
log <- paste(res, collapse = "\n")
u <- fread(out_csv, colClasses = list(character = "cell_id"))

# --- 1. the calibrated types keep EVERY native cell, and gain none -------------
stopifnot("Oligodendrocyte must keep all 900 native anchors" =
            u[anchor_type == "Oligodendrocyte", .N] == 900)
stopifnot("Allen_pericyte must keep all 120 native anchors" =
            u[anchor_type == "Allen_pericyte", .N] == 120)
stopifnot("no calibrated type may take fallback cells" =
            u[anchor_type %in% c("Oligodendrocyte", "Allen_pericyte") &
                source == "fallback", .N] == 0)
cat("calibrated types keep their native anchors intact\n")

# --- 2. the starved types DO get the fallback ---------------------------------
stopifnot("Mona_Schwann must be filled from the fallback" =
            u[anchor_type == "Mona_Schwann cell", .N] == 500)
stopifnot("every starved-type cell must be marked fallback" =
            all(u[anchor_type == "Mona_Schwann cell", source] == "fallback"))
cat("starved types are filled from the fallback\n")

# --- 3. the colliding cell stays with its native type -------------------------
stopifnot("a natively pinned cell must not be re-pinned" =
            u[cell_id == "CELL_N0001", anchor_type] == "Oligodendrocyte")
stopifnot("Cone photoreceptor loses only the colliding cell" =
            u[anchor_type == "Cone photoreceptor", .N] == 499)
stopifnot("no cell may be pinned twice" = !any(duplicated(u$cell_id)))
cat("collisions resolve to the native claim\n")

# --- 4. NA cells are not anchors ----------------------------------------------
stopifnot("cells with NA anchors must not appear" = !any(other %in% u$cell_id))
stopifnot("the union must cover 4 types" = uniqueN(u$anchor_type) == 4)
stopifnot("totals must add up" = nrow(u) == 900 + 120 + 500 + 499)
cat("NA cells excluded; union totals add up\n")

# --- 5. the incoherent starved pool is named ----------------------------------
stopifnot("an incoherent fallback pool must be flagged" =
            grepl("Mona_Schwann cell", log) && grepl("INCOHERENT", log))
stopifnot("a coherent pool must not be flagged as incoherent" =
            !grepl("0.6566", log))
cat("incoherent fallback pools are flagged\n")

# --- 6. an already-anchored fit is refused ------------------------------------
rds2 <- file.path(tmp, "anchored_fit.rds")
saveRDS(list(clust = setNames(rep("x", 10), sprintf("C%02d", 1:10))), rds2)
bad <- system2("Rscript", c(SCRIPT, "--native-rds", rds2, "--fallback", fb_csv,
                            "--out", file.path(tmp, "bad.csv")),
               stdout = TRUE, stderr = TRUE)
stopifnot("a fit with no $anchors must be refused" = !is.null(attr(bad, "status")))
stopifnot("the refusal must say which fit to use" =
            grepl("UNANCHORED", paste(bad, collapse = " ")))
cat("a fit carrying no native anchors is refused by name\n")

unlink(tmp, recursive = TRUE)
cat("all tests passed\n")

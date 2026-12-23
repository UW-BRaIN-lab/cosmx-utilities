#!/usr/bin/env Rscript
# Test for export_fit_labels.R.
#
# The export exists so that pinned and earned calls can be separated in EVERY fit, including
# one run with anchors = NULL -- which still pins the anchors it derives. So the fixture is an
# unanchored-style fit that carries $anchors, and the assertions check the pins come through.
#
#   Rscript pipeline/R/tests/test_export_fit_labels.R

suppressPackageStartupMessages(library(data.table))

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
SCRIPT <- file.path(dirname(dirname(normalizePath(this_file))), "export_fit_labels.R")
stopifnot("cannot locate the script under test" = file.exists(SCRIPT))

tmp <- tempfile("exportfit"); dir.create(tmp)
ids <- sprintf("CELL_%03d", 1:10)
clust <- setNames(c("Oligodendrocyte", "Oligodendrocyte", "OPC", "a", "a", "b",
                    "Oligodendrocyte", "OPC", "z", "a"), ids)
# Cells 1 and 3 are pinned, as insitutype() leaves them: label equals the pinned type.
anchors <- setNames(c("Oligodendrocyte", NA, "OPC", rep(NA, 7)), ids)
prob <- setNames(seq(0.5, 0.95, length.out = 10), ids)

run <- function(fit, name, expect_ok = TRUE) {
  rds <- file.path(tmp, paste0(name, ".rds")); saveRDS(fit, rds)
  out <- file.path(tmp, paste0(name, ".csv"))
  res <- system2("Rscript", c(SCRIPT, "--rds", rds, "--out", out), stdout = TRUE, stderr = TRUE)
  if (expect_ok) {
    stopifnot("script failed" = is.null(attr(res, "status")))
    return(list(log = paste(res, collapse = "\n"),
                dt = fread(out, colClasses = list(character = c("cell_id", "pinned_type")),
                           na.strings = "")))
  }
  list(log = paste(res, collapse = "\n"), status = attr(res, "status"))
}

# --- 1. pins come through, including from an anchors = NULL style fit --------
r <- run(list(clust = clust, anchors = anchors, prob = prob), "ok")
stopifnot("every cell must be exported" = nrow(r$dt) == 10)
stopifnot("pinned cells must be marked" =
            identical(r$dt[!is.na(pinned_type), cell_id], c("CELL_001", "CELL_003")))
stopifnot("unpinned cells must be blank" = r$dt[cell_id == "CELL_002", is.na(pinned_type)])
stopifnot("labels must round-trip" = identical(r$dt$label, unname(clust)))
stopifnot("prob must round-trip" = isTRUE(all.equal(r$dt$prob, unname(prob))))
stopifnot("the summary must count the pins" = grepl("2 pinned", r$log))
cat("pins, labels and posteriors exported\n")

# --- 2. a fit without $anchors still exports, and says so --------------------
r2 <- run(list(clust = clust, prob = prob), "noanchors")
stopifnot("no pins without $anchors" = all(is.na(r2$dt$pinned_type)))
stopifnot("the missing anchors must be flagged" = grepl("no \\$anchors", r2$log))
cat("a fit without $anchors exports and warns\n")

# --- 3. a pinned cell with a different label is refused ----------------------
bad_clust <- clust; bad_clust[["CELL_001"]] <- "OPC"
r3 <- run(list(clust = bad_clust, anchors = anchors, prob = prob), "bad", expect_ok = FALSE)
stopifnot("a broken overwrite must be refused" = !is.null(r3$status))
stopifnot("the refusal must say why" = grepl("overwrite", r3$log))
cat("a pinned cell whose label disagrees is refused\n")

# --- 4. numeric-looking cell ids stay character ------------------------------
num_ids <- c("0001", "0002")
r4 <- run(list(clust = setNames(c("a", "OPC"), num_ids),
               anchors = setNames(c(NA, "OPC"), num_ids)), "numeric")
stopifnot("numeric-looking ids must keep their leading zeros" =
            identical(r4$dt$cell_id, num_ids))
cat("numeric-looking ids keep their leading zeros\n")

unlink(tmp, recursive = TRUE)
cat("all tests passed\n")

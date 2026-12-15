#!/usr/bin/env Rscript
# Test for anchors_io.R's read_anchors_csv().
#
# updateReferenceProfiles() does `anchors <- anchors[rownames(counts)]` and treats NA as "not
# pinned". A vector holding only the anchor cells therefore becomes ALL NA after that subset
# and the fit silently falls back to deriving its own -- the failure mode this file exists to
# prevent, so the padding and the naming are what the assertions are about.
#
#   Rscript pipeline/R/tests/test_anchors_io.R

suppressPackageStartupMessages(library(data.table))
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(dirname(normalizePath(this_file))), "anchors_io.R"))

tmp <- file.path(tempdir(), "anchio"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
CELLS <- sprintf("c_%02d", 1:10)

p <- file.path(tmp, "a.csv")
fwrite(data.table(cell_id = c("c_03", "c_07", "c_01"),
                  anchor_type = c("Rod", "Cone", "Rod")), p)
got <- suppressMessages(read_anchors_csv(p, CELLS))

stopifnot("covers every cell" = length(got) == length(CELLS))
stopifnot("named in the counts matrix's own order" = identical(names(got), CELLS))
stopifnot("non-anchors are NA" = sum(is.na(got)) == 7L)
stopifnot("anchors land on the right cells" =
            identical(unname(got[c("c_01", "c_03", "c_07")]), c("Rod", "Rod", "Cone")))
stopifnot("character, not factor" = is.character(got))
cat("pads to the full cell list, in order, NA elsewhere\n")

# The subset updateReferenceProfiles() performs must not lose anything.
stopifnot("survives the rownames subset" = sum(!is.na(got[rev(CELLS)])) == 3L)
cat("survives anchors[rownames(counts)]\n")

# Cells not in the counts matrix are dropped, not an error -- a list built on the full cohort
# is reusable on a subsample.
p2 <- file.path(tmp, "b.csv")
fwrite(data.table(cell_id = c("c_02", "GHOST_1", "GHOST_2"),
                  anchor_type = c("Rod", "Cone", "Cone")), p2)
msgs <- character(0)
got2 <- withCallingHandlers(read_anchors_csv(p2, CELLS),
                            message = function(m) { msgs <<- c(msgs, conditionMessage(m))
                                                    invokeRestart("muffleMessage") })
stopifnot("absent cells are dropped" = sum(!is.na(got2)) == 1L)
stopifnot("and the drop is reported" = any(grepl("not in the counts matrix", msgs)))
cat("drops cells the counts matrix does not have, and says so\n")

# A cell pinned to two types would make the overwrite order-dependent: refuse it.
p3 <- file.path(tmp, "c.csv")
fwrite(data.table(cell_id = c("c_04", "c_04"), anchor_type = c("Rod", "Cone")), p3)
err <- tryCatch({ read_anchors_csv(p3, CELLS); NULL }, error = conditionMessage)
stopifnot("duplicate pins are refused" = !is.null(err) && grepl("more than one type", err))
cat("refuses a cell pinned to two types\n")

# No overlap at all is a wiring mistake (wrong cohort, wrong ids) and must not pass silently.
p4 <- file.path(tmp, "d.csv")
fwrite(data.table(cell_id = c("X1", "X2"), anchor_type = c("Rod", "Rod")), p4)
err2 <- tryCatch({ read_anchors_csv(p4, CELLS); NULL }, error = conditionMessage)
stopifnot("a disjoint list is refused" = !is.null(err2) && grepl("none of", err2))
cat("refuses a list that shares no cell with the counts matrix\n")

# Numeric-looking ids must stay character, or the join silently misses.
p5 <- file.path(tmp, "e.csv")
fwrite(data.table(cell_id = c("100", "200"), anchor_type = c("Rod", "Cone")), p5)
got5 <- suppressMessages(read_anchors_csv(p5, c("100", "200", "300")))
stopifnot("numeric-looking ids still match" = sum(!is.na(got5)) == 2L)
cat("numeric-looking cell ids stay character\n")

# A missing column is a wrong-file mistake, not a silent empty list.
p6 <- file.path(tmp, "f.csv")
fwrite(data.table(cell_id = "c_01", type = "Rod"), p6)
err3 <- tryCatch({ read_anchors_csv(p6, CELLS); NULL }, error = conditionMessage)
stopifnot("a missing anchor_type column is refused" =
            !is.null(err3) && grepl("anchor_type", err3))
cat("refuses a CSV without an anchor_type column\n")

cat("all tests passed\n")

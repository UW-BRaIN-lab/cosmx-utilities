#!/usr/bin/env Rscript
# Read an explicit anchor list (rank_anchors.R's output) into the vector insitutype() wants.
#
# insitutype() takes `anchors` as a character vector named by cell id, covering EVERY cell in
# counts, with NA for cells that are not anchors -- updateReferenceProfiles() subsets it by
# rownames(counts) and treats NA as "not pinned". A vector holding only the anchor cells
# silently becomes a vector of NAs after that subset, so the padding here is not cosmetic.
#
# Lives apart from the typing driver so it can be tested without InSituType installed.

suppressPackageStartupMessages(library(data.table))

# path: CSV with at least cell_id and anchor_type. cell_ids: rownames of the counts matrix.
read_anchors_csv <- function(path, cell_ids) {
  dt <- data.table::fread(path, colClasses = list(character = "cell_id"))
  stopifnot("anchors CSV needs a cell_id column" = "cell_id" %in% names(dt))
  stopifnot("anchors CSV needs an anchor_type column" = "anchor_type" %in% names(dt))
  dt[, cell_id := as.character(cell_id)]
  dt[, anchor_type := as.character(anchor_type)]

  dup <- dt[duplicated(cell_id), unique(cell_id)]
  if (length(dup)) {
    stop(sprintf("anchors CSV pins %d cell(s) to more than one type, e.g. %s",
                 length(dup), paste(utils::head(dup, 3), collapse = ", ")))
  }

  out <- rep(NA_character_, length(cell_ids))
  names(out) <- cell_ids
  hit <- dt$cell_id %in% cell_ids
  if (!any(hit)) {
    stop("none of the anchors CSV's cell_id values appear in the counts matrix")
  }
  out[dt$cell_id[hit]] <- dt$anchor_type[hit]
  if (!all(hit)) {
    message(sprintf("anchors: %d of %d listed cells are not in the counts matrix, dropped",
                    sum(!hit), nrow(dt)))
  }
  message(sprintf("anchors: %d cells pinned over %d types (%.2f%% of %d cells)",
                  sum(!is.na(out)), length(unique(stats::na.omit(out))),
                  100 * mean(!is.na(out)), length(out)))
  out
}

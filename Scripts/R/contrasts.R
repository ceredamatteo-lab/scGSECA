# scGSECA - contrasts between groups of cells, from one metadata column.
#
# make_contrasts(labels, mode): labels is named by cell. Returns a named list of
# two-level factors, named by cell; in "A_vs_B" the second level (X) is A and the
# first (Y) is B, so shift and delta read as A minus B.
#   "1vsrest": every group against all other cells ("A_vs_rest")
#   "1vs1":    every pair of groups ("A_vs_B", A before B in sorted order)
# Labels are matched exactly (%in%), so "E5" never picks up "E5.early". Cells with
# a missing label are left out.

sort_labels <- function(x) {
  u <- unique(x)
  num <- suppressWarnings(as.numeric(u))
  if (!anyNA(num)) u[order(num)] else sort(u)
}

make_contrasts <- function(labels, mode = c("1vsrest", "1vs1")) {
  mode <- match.arg(mode)
  if (is.null(names(labels))) stop("make_contrasts: labels must be named by cell")
  lab <- as.character(labels)
  names(lab) <- names(labels)
  lab <- lab[!is.na(lab)]
  groups <- sort_labels(lab)
  if (length(groups) < 2) stop("make_contrasts: at least two groups are needed; found ", length(groups))
  out <- list()
  if (mode == "1vsrest") {
    for (g in groups) {
      f <- factor(ifelse(lab %in% g, g, "rest"), levels = c("rest", g))
      names(f) <- names(lab)
      out[[paste0(g, "_vs_rest")]] <- f
    }
  } else {
    for (i in seq_along(groups)[-length(groups)]) for (j in (i + 1):length(groups)) {
      a <- groups[i]; b <- groups[j]
      keep <- lab %in% c(a, b)
      f <- factor(lab[keep], levels = c(b, a))
      names(f) <- names(lab)[keep]
      out[[paste0(a, "_vs_", b)]] <- f
    }
  }
  out
}

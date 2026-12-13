# Helpers for Scripts/applications/prepare.R.

# Tissue, subset and patient from the cell IDs of the Smart-seq2 T-cell sets (GSE99254, GSE108989):
# <P|N|T><TC|TH|TR><index>-<patient>, P = blood, N = adjacent normal, T = tumour; TC = CD8, TH = CD4, TR = Treg.
# A patient written as a 2017MMDD date becomes MMDD. IDs of any other form, and other subsets, are dropped.
tcell_meta <- function(cells) {
  m <- regmatches(cells, regexec("^([PNT])(T[CHR])[0-9]+-", cells))
  ok <- lengths(m) == 3
  pt <- sub("^.*-", "", cells); pt <- ifelse(grepl("^20[0-9]{6}$", pt), substr(pt, 5, 8), pt)
  tissue <- c(P = "blood", N = "normal", T = "tumour"); subset <- c(TC = "cd8", TH = "cd4", TR = "treg")
  data.frame(cell = cells[ok], tissue = unname(tissue[vapply(m[ok], `[`, "", 2)]),
             subset = unname(subset[vapply(m[ok], `[`, "", 3)]), donor = pt[ok])
}

# One row per gene symbol: of repeated symbols, the row with the highest mean is kept (for log-scale values,
# which cannot be summed).
one_row_per_symbol <- function(x) {
  x <- x[order(-rowMeans(x)), , drop = FALSE]
  x <- x[!duplicated(rownames(x)), , drop = FALSE]
  x[sort(rownames(x)), , drop = FALSE]
}

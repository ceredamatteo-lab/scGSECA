#!/usr/bin/env Rscript
# scGSECA from the command line: one CSV and one EC map (PDF) per contrast.
#
#   Rscript Scripts/R/run_scgseca.R --tpm TPM.rds --metadata meta.csv --feature COL \
#     --sets sets.gmt --out DIR [--donor COL] [--mode 1vsrest|1vs1] [--n-perm N] [--fdr 0.05]
#
# --tpm       genes x cells TPM matrix: .rds, or .csv/.tsv with gene names in the first column
# --metadata  .csv/.tsv, one row per cell; the cell names are in a column called "cell",
#             or in the first column
# --feature   metadata column whose groups are compared
# --donor     metadata column with the donor of each cell (optional: without it all cells
#             are treated as one sample)
# --sets      gene sets: .gmt, or .rds holding a named list of gene vectors
# --mode      1vsrest (default) or 1vs1
# --n-perm    permutations (default: max(1000, 20 x number of sets))
# Cells, donors and genes are matched by name. Run from the repository root.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
usage <- paste("usage: run_scgseca.R --tpm F --metadata F --feature COL --sets F --out DIR",
               "[--donor COL] [--mode 1vsrest|1vs1] [--n-perm N] [--fdr 0.05]")
need <- c("tpm", "metadata", "feature", "sets", "out")
miss <- need[vapply(need, function(n) is.null(opt(n)), logical(1))]
if (length(miss)) {
  message("run_scgseca: missing ", paste0("--", miss, collapse = ", "), "\n", usage)
  quit(save = "no", status = 1)
}

script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "Scripts/R"
}
for (f in c("sc_classes.R", "sc_score.R", "sc_gseca.R", "sc_ecmap.R", "contrasts.R"))
  source(file.path(script_dir(), f))

read_table <- function(path) {
  sep <- if (grepl("\\.tsv(\\.gz)?$|\\.txt(\\.gz)?$", path)) "\t" else ","
  utils::read.table(path, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE,
                    quote = "\"", comment.char = "")
}
read_tpm <- function(path) {
  if (grepl("\\.rds$", path)) return(as.matrix(readRDS(path)))
  x <- read_table(path); m <- as.matrix(x[, -1, drop = FALSE]); rownames(m) <- x[[1]]; m
}
read_sets <- function(path) {
  if (grepl("\\.rds$", path)) return(readRDS(path))
  lines <- strsplit(readLines(path), "\t")
  stats::setNames(lapply(lines, function(l) setdiff(l[-(1:2)], "")), vapply(lines, `[`, "", 1))
}

tpm <- read_tpm(opt("tpm"))
meta <- read_table(opt("metadata"))
cell_col <- if ("cell" %in% names(meta)) "cell" else names(meta)[1]
for (col in c(opt("feature"), opt("donor")))
  if (!col %in% names(meta)) {
    message("run_scgseca: metadata has no column '", col, "'; columns: ", paste(names(meta), collapse = ", "))
    quit(save = "no", status = 1)
  }
labels <- stats::setNames(meta[[opt("feature")]], meta[[cell_col]])
donor <- if (!is.null(opt("donor"))) stats::setNames(as.character(meta[[opt("donor")]]), meta[[cell_col]])
sets <- read_sets(opt("sets"))
fdr <- as.numeric(opt("fdr", "0.05"))
n_perm <- if (!is.null(opt("n-perm"))) as.integer(opt("n-perm")) else max(1000, 20 * length(sets))

classes <- assign_classes(tpm)
contrasts <- make_contrasts(labels[colnames(classes)], opt("mode", "1vsrest"))
out <- opt("out"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
safe <- function(x) gsub("[^A-Za-z0-9._+-]", "_", x)

for (nm in names(contrasts)) {
  cohort <- contrasts[[nm]]
  k <- classes[, names(cohort), drop = FALSE]
  res <- scgseca(k, cohort, sets, if (!is.null(donor)) donor[names(cohort)], n_perm = n_perm)
  utils::write.csv(res, file.path(out, paste0(safe(nm), ".csv")), row.names = FALSE)
  pdf_file <- file.path(out, paste0(safe(nm), "_ecmap.pdf"))
  h <- sc_ecmap(res, fdr = fdr, file = pdf_file)
  if (is.null(h)) {                       # nothing passed: a one-page note, so every contrast has a PDF
    grDevices::pdf(pdf_file, width = 7, height = 2)
    graphics::plot.new(); graphics::text(0.5, 0.5, sprintf("%s: no gene set with FDR <= %g", nm, fdr))
    grDevices::dev.off()
  }
  message(sprintf("run_scgseca: %s: %d of %d sets at FDR <= %g", nm, sum(res$fdr <= fdr), nrow(res), fdr))
}

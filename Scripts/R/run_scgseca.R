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
known <- c("tpm", "metadata", "feature", "sets", "out", "donor", "mode", "n-perm", "fdr")
flags <- sub("^--", "", grep("^--", args, value = TRUE))
bad <- setdiff(flags, known)
if (length(bad)) {
  message("run_scgseca: unknown option ", paste0("--", bad, collapse = ", "), "\n", usage)
  quit(save = "no", status = 1)
}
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
                    quote = "\"", comment.char = "", na.strings = c("", "NA"))
}
# A matrix, or a data frame whose first column holds gene ids (run_normalization.R output).
as_numeric_matrix <- function(x) {
  if (is.data.frame(x)) {
    if (!is.numeric(x[[1]])) { rn <- as.character(x[[1]]); x <- x[-1]; rownames(x) <- rn }
    x <- as.matrix(x)
  }
  if (!is.numeric(x)) stop("run_scgseca: the TPM table is not numeric (besides one gene-id column)")
  x
}
read_tpm <- function(path) {
  if (grepl("\\.rds$", path)) return(as_numeric_matrix(readRDS(path)))
  x <- utils::read.table(path, sep = if (grepl("\\.tsv|\\.txt", path)) "\t" else ",", header = TRUE,
                         check.names = FALSE, row.names = 1)
  as_numeric_matrix(x)
}
read_sets <- function(path) {
  if (grepl("\\.rds$", path)) return(readRDS(path))
  lines <- strsplit(readLines(path), "\t")
  lines <- lines[lengths(lines) > 0 & vapply(lines, function(l) nzchar(l[1]), logical(1))]
  stats::setNames(lapply(lines, function(l) setdiff(l[-(1:2)], "")), vapply(lines, `[`, "", 1))
}
# Cell names: a column called "cell", else row names (R-written tables), else the first column.
cell_names <- function(meta) {
  if ("cell" %in% names(meta)) return(as.character(meta$cell))
  rn <- rownames(meta)
  if (!identical(rn, as.character(seq_len(nrow(meta))))) return(rn)
  if (names(meta)[1] == "") return(as.character(meta[[1]]))
  as.character(meta[[1]])
}

fail <- function(...) { message("run_scgseca: ", ...); quit(save = "no", status = 1) }
tpm <- tryCatch(read_tpm(opt("tpm")), error = function(e) fail(conditionMessage(e)))
meta <- read_table(opt("metadata"))
if (names(meta)[1] == "" && !"cell" %in% names(meta)) {     # write.csv with row names
  rownames(meta) <- as.character(meta[[1]]); meta <- meta[-1]
}
cells <- cell_names(meta)
for (col in c(opt("feature"), opt("donor")))
  if (!col %in% names(meta)) fail("metadata has no column '", col, "'; columns: ", paste(names(meta), collapse = ", "))

common <- intersect(colnames(tpm), cells)
if (length(common) == 0)
  fail("no cell names in common between the TPM matrix and the metadata; first TPM cells: ",
       paste(utils::head(colnames(tpm), 3), collapse = ", "), "; first metadata cells: ",
       paste(utils::head(cells, 3), collapse = ", "))
n_tpm_only <- length(setdiff(colnames(tpm), cells)); n_meta_only <- length(setdiff(cells, colnames(tpm)))
if (n_tpm_only || n_meta_only)
  message(sprintf("run_scgseca: %d TPM cells are not in the metadata and %d metadata cells are not in the TPM matrix; both are left out",
                  n_tpm_only, n_meta_only))
labels <- stats::setNames(meta[[opt("feature")]], cells)[common]
donor <- if (!is.null(opt("donor"))) stats::setNames(as.character(meta[[opt("donor")]]), cells)[common]
missing <- is.na(labels) | (if (!is.null(donor)) is.na(donor) else FALSE)
if (any(missing)) {
  message(sprintf("run_scgseca: %d cells with a missing label%s were left out", sum(missing),
                  if (!is.null(donor)) " or donor" else ""))
  labels <- labels[!missing]; if (!is.null(donor)) donor <- donor[!missing]
}
if (is.null(donor))
  message("run_scgseca: running without --donor: all cells are treated as one sample (labels shuffled across all cells)")
sets <- read_sets(opt("sets"))
fdr <- as.numeric(opt("fdr", "0.05"))
n_perm_opt <- opt("n-perm")

classes <- assign_classes(tpm[, names(labels), drop = FALSE])
contrasts <- make_contrasts(labels, opt("mode", "1vsrest"))
out <- opt("out"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
safe <- function(x) gsub("[^A-Za-z0-9._+-]", "_", x)
failed <- character(0)

for (nm in names(contrasts)) {
  ok <- tryCatch({
    cohort <- contrasts[[nm]]
    k <- classes[, names(cohort), drop = FALSE]
    d <- if (!is.null(donor)) donor[names(cohort)]
    res <- if (is.null(n_perm_opt)) scgseca(k, cohort, sets, d)      # default uses the sets that overlap the matrix
           else scgseca(k, cohort, sets, d, n_perm = as.integer(n_perm_opt))
    utils::write.csv(res, file.path(out, paste0(safe(nm), ".csv")), row.names = FALSE)
    pdf_file <- file.path(out, paste0(safe(nm), "_ecmap.pdf"))
    h <- sc_ecmap(res, fdr = fdr, file = pdf_file)
    if (is.null(h)) {                     # nothing passed: a one-page note, so every contrast has a PDF
      grDevices::pdf(pdf_file, width = 7, height = 2)
      graphics::plot.new(); graphics::text(0.5, 0.5, sprintf("%s: no gene set with FDR <= %g", nm, fdr))
      grDevices::dev.off()
    }
    message(sprintf("run_scgseca: %s: %d of %d sets at FDR <= %g (n_perm %d)",
                    nm, sum(res$fdr <= fdr), nrow(res), fdr, attr(res, "n_perm")))
    TRUE
  }, error = function(e) {
    writeLines(conditionMessage(e), file.path(out, paste0(safe(nm), ".error.txt")))
    message(sprintf("run_scgseca: %s failed: %s", nm, conditionMessage(e)))
    FALSE
  })
  if (!ok) failed <- c(failed, nm)
}
if (length(failed)) {
  message(sprintf("run_scgseca: %d of %d contrasts failed: %s", length(failed), length(contrasts),
                  paste(failed, collapse = ", ")))
  quit(save = "no", status = 1)
}

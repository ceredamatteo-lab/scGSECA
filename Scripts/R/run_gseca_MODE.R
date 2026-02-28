#!/usr/bin/env Rscript
# =============================================================================
# Run GSECA with Contrast Mode Selection
# =============================================================================
#
# Performs scGSECA with a configurable contrast mode:
#   - "1vsrest": Each phenotype label is compared against all others combined.
#   - "1vs1":    All pairwise comparisons between phenotype labels.
#
# Usage:
#   Rscript run_gseca_MODE.R EXPRESSION METADATA FEATURE GENESET OUTPUT MODE [NCPU]
#
# Arguments:
#   EXPRESSION - Path to the expression object RDS file.
#   METADATA   - Path to the metadata TSV file.
#   FEATURE    - Column name in metadata to use as contrast variable.
#   GENESET    - Path to the gene set file (.gmt or .rds).
#   OUTPUT     - Output path (RDS file or directory).
#   MODE       - Contrast mode: "1vsrest" or "1vs1".
#   NCPU       - (Optional) Number of parallel cores.
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_gseca_MODE.R EXPRESSION METADATA FEATURE GENESET OUTPUT MODE [NCPU]"
validmode <- "MODE should be set to '1vsrest' or '1vs1'"

if (length(args) < 6) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

EXPRESSION <- args[1]
METADATA   <- args[2]
FEATURE    <- args[3]
GENESET    <- args[4]
OUTPUT     <- args[5]
MODE       <- args[6]
NCPU       <- args[7]

if (MODE != "1vsrest" & MODE != "1vs1") {
  message("[!] Invalid MODE argument.")
  message(validmode)
  quit(save = "no", status = 0, runLast = TRUE)
}

# --- Source Dependencies -----------------------------------------------------

source("Scripts/R/scGSECA_general_config.R")

# --- Read Input Data ---------------------------------------------------------

message(" -- reading: ", EXPRESSION)
expr <- readRDS(EXPRESSION)

message(" -- reading: ", METADATA)
metadata <- read.delim(METADATA)

message(" -- reading: ", GENESET)
if (grepl("\\.gmt$", GENESET)) {
  geneset <- read.gmt.file(GENESET)
} else if (grepl("\\.rds$", GENESET)) {
  geneset <- readRDS(GENESET)
}

geneset <- prepare_pl(geneset, expr$expr_class[[1]])

# --- Set Contrast Labels -----------------------------------------------------

contrast_labels <- list()
contrast_features <- unique(metadata[, FEATURE])

if (MODE == "1vsrest") {
  # One-vs-rest: each phenotype vs all others
  if (length(contrast_features) == 2) {
    contrast_features <- contrast_features[2]
  }

  for (i in contrast_features) {
    L <- metadata[, FEATURE]
    names(L) <- metadata[, "Sample"]
    L[which(L == i)] <- "CASE"
    L[which(L != "CASE")] <- "CNTR"
    contrast_labels[[i]] <- L
  }
} else {
  # One-vs-one: all pairwise comparisons
  contrast_features <- combn(contrast_features, 2, simplify = FALSE)

  for (i in contrast_features) {
    L <- metadata[, FEATURE]
    index <- which(grepl(paste0(i[1], "|", i[2]), L))
    L <- L[index]
    names(L) <- metadata[index, "Sample"]
    L[which(L == i[1])] <- "CASE"
    L[which(L != "CASE")] <- "CNTR"
    contrast_labels[[paste0(i[1], "_VS_", i[2])]] <- L
  }
}

# --- Run GSECA ---------------------------------------------------------------

contrast_res <- list()

for (i in names(contrast_labels)) {
  message(" -- processing: ", i)
  expr$mixture_model$type <- contrast_labels[[i]][expr$mixture_model$SampleID]
  gcr   <- new_gene_class_representation(r = expr, pl = geneset, correction = "fdr")
  gseca <- GSECA(pl = geneset, gcr, correction = "fdr")
  res   <- unique(subset(gseca, sig)[, c("gene_set", "AS")])
  res   <- res[order(res$AS), ]
  contrast_res[[i]] <- list(gcr = gcr, gseca = gseca, res = res)
}

# --- Save Results ------------------------------------------------------------

gs_nm <- gsub("\\.(gmt|rds)$|", "", basename(GENESET))
gs_nm <- gsub("\\.", "_", gs_nm)

if (grepl("\\.rds$", OUTPUT)) {
  outfile <- OUTPUT
} else {
  outfile <- paste0(OUTPUT, "/contrast_res.", gs_nm, ".",
                    gsub("\\.", "_", FEATURE), ".", MODE, ".rds")
}

message(" -- saving results to: ", outfile)
saveRDS(contrast_res, file = outfile)

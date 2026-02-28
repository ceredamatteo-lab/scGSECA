#!/usr/bin/env Rscript
# =============================================================================
# Run Gene Set Enrichment Class Analysis (GSECA)
# =============================================================================
#
# Performs scGSECA on discretized expression data with respect to a metadata
# feature (e.g., cell type, condition). Computes the Association Score (AS)
# for each gene set across expression classes.
#
# Usage:
#   Rscript run_gseca.R EXPRESSION METADATA FEATURE GENESET OUTPUT [NCPU]
#
# Arguments:
#   EXPRESSION - Path to the expression object RDS file.
#   METADATA   - Path to the metadata TSV file (must include 'Sample' column).
#   FEATURE    - Column name in metadata to use as contrast variable.
#   GENESET    - Path to the gene set file (.gmt or .rds).
#   OUTPUT     - Output path (RDS file or directory).
#   NCPU       - (Optional) Number of parallel cores.
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_gseca.R EXPRESSION METADATA FEATURE GENESET OUTPUT [NCPU]"

if (length(args) < 5) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

EXPRESSION <- args[1]
METADATA   <- args[2]
FEATURE    <- args[3]
GENESET    <- args[4]
OUTPUT     <- args[5]
NCPU       <- args[6]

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

# --- Set Contrast Labels (1 vs rest) -----------------------------------------

contrast_labels <- list()
contrast_features <- unique(metadata[, FEATURE])

# Avoid duplicate comparison when there are only 2 phenotypes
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
  outfile <- paste0(OUTPUT, "/contrast_res.", gs_nm, ".", gsub("\\.", "_", FEATURE), ".rds")
}

message(" -- saving results to: ", outfile)
saveRDS(contrast_res, file = outfile)

#!/usr/bin/env Rscript
# =============================================================================
# Run Normalization: Counts to TPM
# =============================================================================
#
# Reads a raw count matrix and normalizes it to TPM (Transcripts Per Million)
# using gene length information.
#
# Usage:
#   Rscript run_normalization.R COUNTS MAP OUTFILE GENE_ENCODING
#
# Arguments:
#   COUNTS        - Path to the raw count CSV file (genes x cells).
#   MAP           - Path to the gene length map RDS file.
#   OUTFILE       - Output path for the TPM-normalized RDS file.
#   GENE_ENCODING - Gene identifier type: "ENSEMBL" or "GENE_NAME".
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_normalization.R COUNTS MAP OUTFILE GENE_ENCODING"

if (length(args) < 4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

path_counts   <- as.character(args[1])
path_map      <- as.character(args[2])
outfile       <- as.character(args[3])
gene_encoding <- as.character(args[4])

# --- Source Dependencies -----------------------------------------------------

source("Scripts/R/scGSECA_general_config.R")

# --- Read and Normalize ------------------------------------------------------

counts <- read.csv(path_counts, header = TRUE, row.names = 1)

tpm <- fromCountsToTPMs(
  counts        = counts,
  path_map      = path_map,
  gene_encoding = gene_encoding
)

colnames(tpm)[1] <- "ensembl_gene_id"

message(" -- saving to: ", outfile)
saveRDS(tpm, file = outfile)

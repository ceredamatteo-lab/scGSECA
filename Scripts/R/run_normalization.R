#!/usr/bin/env Rscript
#
# Run Normalization #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_normalization.R COUNTS MAP OUTFILE GENE_ENCODING"

# Parse arguments 
if(length(args) <4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Src files/functions
source('Scripts/legacy/scGSECA_general_config.R')  # normalization helpers; the statistics in that file are retired

path_counts   <- as.character(args[1])
path_map      <- as.character(args[2])
outfile       <- as.character(args[3])
gene_encoding <- as.character(args[4])

# 1. Read and normalize ----
counts <- read.csv(path_counts, header = T, row.names = 1)
map <- readRDS(path_map)

tpm <- fromCountsToTPMs(counts = counts
                        , path_map = path_map
                        , gene_encoding = gene_encoding)

colnames(tpm)[1] <- 'ensembl_gene_id'

message(" -- saving to: ", outfile)
saveRDS(tpm, file = outfile)

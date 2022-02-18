#!/usr/bin/env Rscript
#
# Run Generate Data #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_simulateData.R RAW_DATA_FILENAME NORM_DATA_FILENAME OUTDIR NCELLS B P G FC"

if(length(args)!= 8) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
RAW_DATA_FILENAME    = args[1]
NORM_DATA_FILENAME   = args[2]
OUTDIR               = args[3]
NCELLS               = args[4]
B                    = args[5]
P                    = args[6]
G                    = args[7]
FC                   = args[8]

# Src files/functions
source('Scripts/R/simData_scGSECA_config.R')

# 1. Run preprocessing =====

generateDatafromRealDataset(RAW_DATA_FILENAME = RAW_DATA_FILENAME  # matrix should be genes X cells ("ensembl_gene_id" column is allowed) 
                            , NORM_DATA_FILENAME = NORM_DATA_FILENAME # matrix should be genes X cells ("ensembl_gene_id" column is allowed)
                            , OUTDIR = OUTDIR
                            , NCELLS = NCELLS
                            , b = B   
                            , p = P
                            , g = G   
                            , fc = FC)

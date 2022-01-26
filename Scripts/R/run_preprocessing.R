#!/usr/bin/env Rscript
#
# Run Preprocessing #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_preprocessing.R FILENAME OUTDIR NCORES NBOOT"

if(length(args)<5) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
FILENAME = args[1]
OUTDIR   = args[2]
NCORES   = args[3]
NBOOT    = args[4]

# Src files/functions
source('Scripts/R/scGSECA_general_config.R')
source('Scripts/R/scPreprocessing_config.R')

# Input files pattern
pattern_expression_match = '_TPM_proteincoding.rds'

# 1. Run preprocessing =====
start_time <- Sys.time()
preprocessingModelSelection(filename = FILENAME  # matrix should be genes X cells ("ensembl_gene_id" column is allowed)
                            , OUTDIR = OUTDIR
                            , NCORES = NCORES
                            , nboot = NBOOT
                            , pattern_expression_match = pattern_expression_match)

# 2. Save =====
end_time <- Sys.time()
time_taken = end_time - start_time

dataset_name <- str_match(FILENAME, pattern_expression_match)[,1]
time_df <- data.frame("dataset"= dataset_name
                      ,"time_taken" = paste0(round(as.numeric(time.taken),4)
                                           ,attr(time.taken, "units")))
write.table(time_df, file = paste0(OUTDIR, '/', dataset_name, '/time_taken.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)

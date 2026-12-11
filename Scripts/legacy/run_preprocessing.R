#!/usr/bin/env Rscript
#
# Run Preprocessing #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_preprocessing.R FILENAME OUTDIR NCORES NBOOT FILTER_THR"

if(length(args)<4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
FILENAME = args[1]
OUTDIR   = args[2]
NCORES   = args[3]
NBOOT    = args[4]

FILTER_THR = args[5]

# Src files/functions
source('Scripts/R/scGSECA_general_config.R')
source('Scripts/R/scPreprocessing_config.R')

# Input files pattern

# 1. Run preprocessing =====
start_time <- Sys.time()

dataset_name <- basename(dirname(FILENAME))
message(" Dataset: ",dataset_name)

if(!is.na(FILTER_THR) && FILTER_THR!="NA" && !is.null(FILTER_THR) &&  FILTER_THR!="NULL"){
  USE_FILTER = T
} else {
  USE_FILTER = F
}

preprocessingModelSelection(FILENAME = FILENAME  # matrix should be genes X cells ("ensembl_gene_id" column is allowed)
                            , OUTDIR = OUTDIR
                            , NCORES = NCORES
                            , nboot = NBOOT
                            , use_filter = USE_FILTER
                            , filter_thr = FILTER_THR)

# 2. Save =====
end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df      <- data.frame("dataset"= dataset_name
                           ,"time_taken" = paste0(round(as.numeric(time_taken),4),attr(time_taken, "units")))

write.table(time_df, file = paste0(OUTDIR, '/preprocessing/time_taken.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)

#!/usr/bin/env Rscript

setwd('/scratchnet/cgb_epi/')

# Src files/functions
source("/hpcnfs/data/cgb_epi/scGSECA/Scripts/R/scGSECA_general_config.R")
source("/hpcnfs/data/cgb_epi/scGSECA/Scripts/R/scPreprocessing_config.R")


# Parse arguments 
args=commandArgs(trailingOnly = TRUE)

usage <- "preprocessing.R FILENAME DIR NCORES OUTDIR NBOOT"

if(length(args)<5) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}



FILENAME = arguments[1]

DIR = arguments[2]

NCORES = arguments[3]

OUTDIR = arguments[4]

NBOOT = arguments[5]

start_time <- Sys.time()

preprocessingModelSelection(filename = FILENAME, #matrix should be genes X cells ("ensembl_gene_id" column is allowed)
                            DIR = DIR,
                            OUTDIR = OUTDIR, 
                            NCORES = NCORES, 
                            nboot = NBOOT)



end_time <- Sys.time()
time_taken = end_time - start_time

dataset_name <- str_match(FILENAME, '_TPM_proteincoding.rds')[,1]

time_df <- data.frame("dataset"= dataset_name
                      ,"time_taken" = paste0(round(as.numeric(time.taken),4)
                                           ,attr(time.taken, "units")))
write.table(time_df, file = paste0(OUTDIR, '/', dataset_name, '/time_taken.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)
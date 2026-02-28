#!/usr/bin/env Rscript
# =============================================================================
# Run Preprocessing: GMM Model Selection
# =============================================================================
#
# Fits Gaussian Mixture Models (1 and 2 components) to each cell's gene
# expression distribution via bootstrapped model selection (BIC). Determines
# whether each cell is best described by a unimodal or bimodal distribution.
#
# Usage:
#   Rscript run_preprocessing.R FILENAME OUTDIR NCORES NBOOT [FILTER_THR]
#
# Arguments:
#   FILENAME   - Path to the expression matrix RDS file (genes x cells).
#   OUTDIR     - Output directory for preprocessing results.
#   NCORES     - Number of parallel cores.
#   NBOOT      - Number of bootstrap iterations.
#   FILTER_THR - (Optional) Expression threshold for filtering.
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_preprocessing.R FILENAME OUTDIR NCORES NBOOT [FILTER_THR]"

if (length(args) < 4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

FILENAME   <- args[1]
OUTDIR     <- args[2]
NCORES     <- args[3]
NBOOT      <- args[4]
FILTER_THR <- args[5]

# --- Source Dependencies -----------------------------------------------------

source("Scripts/R/scGSECA_general_config.R")
source("Scripts/R/scPreprocessing_config.R")

# --- Run Preprocessing -------------------------------------------------------

start_time <- Sys.time()
dataset_name <- basename(dirname(FILENAME))
message(" Dataset: ", dataset_name)

use_filter <- !is.na(FILTER_THR) && FILTER_THR != "NA" &&
  !is.null(FILTER_THR) && FILTER_THR != "NULL"

preprocessingModelSelection(
  FILENAME   = FILENAME,
  OUTDIR     = OUTDIR,
  NCORES     = NCORES,
  nboot      = NBOOT,
  use_filter = use_filter,
  filter_thr = FILTER_THR
)

# --- Save Elapsed Time -------------------------------------------------------

end_time <- Sys.time()
time_taken <- end_time - start_time

time_df <- data.frame(
  dataset    = dataset_name,
  time_taken = paste0(round(as.numeric(time_taken), 4), attr(time_taken, "units"))
)

write.table(
  time_df,
  file      = paste0(OUTDIR, "/preprocessing/time_taken.txt"),
  row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE
)

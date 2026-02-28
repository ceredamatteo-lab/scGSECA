#!/usr/bin/env Rscript
# =============================================================================
# Run Data Simulation
# =============================================================================
#
# Generates synthetic single-cell RNA-seq data from a real dataset using
# SPARSim. Introduces controlled differential expression in specified gene
# sets for benchmarking scGSECA.
#
# Usage:
#   Rscript run_simulateData.R RAW NORM OUTDIR NCELLS B P G FC
#
# Arguments:
#   RAW    - Path to the raw count data file.
#   NORM   - Path to the normalized (TPM) expression matrix RDS file.
#   OUTDIR - Output directory for simulated data.
#   NCELLS - Number of cells to simulate.
#   B      - Beta: fraction of differentially enriched gene sets.
#   P      - Gene set size (number of genes per set).
#   G      - Gamma: fraction of DE genes within each DE gene set.
#   FC     - Fold change for differential expression.
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_simulateData.R RAW NORM OUTDIR NCELLS B P G FC"

if (length(args) != 8) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

RAW_DATA_FILENAME  <- args[1]
NORM_DATA_FILENAME <- args[2]
OUTDIR             <- args[3]
NCELLS             <- args[4]
B                  <- args[5]
P                  <- args[6]
G                  <- args[7]
FC                 <- args[8]

# --- Source Dependencies -----------------------------------------------------

source("Scripts/R/simData_scGSECA_config.R")

# --- Run Simulation ----------------------------------------------------------

generateDatafromRealDataset(
  RAW_DATA_FILENAME  = RAW_DATA_FILENAME,
  NORM_DATA_FILENAME = NORM_DATA_FILENAME,
  OUTDIR             = OUTDIR,
  NCELLS             = NCELLS,
  b                  = B,
  p                  = P,
  g                  = G,
  fc                 = FC
)

# =============================================================================
# Title: Test Gaussian Mixture Model Fitting
# Description: Fits Gaussian mixture models to the whole transcriptome of a
#   single-cell dataset using bootstrapping. Evaluates mixture information
#   criteria across bootstrap iterations and saves the results.
# =============================================================================

# --- Command-Line Arguments --------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
path_sce_obj <- as.character(args[1])

# --- Load Packages -----------------------------------------------------------
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
suppressWarnings(suppressMessages(library(Matrix)))

# --- Source Scripts -----------------------------------------------------------
source("Scripts/01_preprocessing_FMM_component_analysis_internal_boot-2.R")
source("../GSECA/Scripts/config.R")

# --- Configuration -----------------------------------------------------------
path_results <- file.path(dirname(path_sce_obj), "whole_transcriptome")

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

# --- Parameters --------------------------------------------------------------
assay_var <- "logcounts"
ncores <- 2
nboot <- 10

# --- Load Dataset ------------------------------------------------------------
sce <- readRDS(path_sce_obj)

m <- assay(sce, assay_var)
m <- Matrix(as.matrix(m), sparse = TRUE)

# --- Model Dataset with Bootstrapping ----------------------------------------
mm_gwc <- list()
for (i in seq_len(nboot)) {
  message("[boot] iteration: ", i)
  mm_gwc[[i]] <- cbind.data.frame(
    type = "GWC",
    mixture_information_criteria_for_eval(m, nc = ncores)
  )
  mm_gwc[[i]]$boot <- i
}

outfile <- file.path(path_results, paste0("test_comp_boot", nboot, ".rds"))
saveRDS(mm_gwc, file = outfile)

# =============================================================================
# Title: GMM Fitting and Model Selection Pipeline
# Description:
#   Command-line script that runs bootstrapped GMM component analysis on a
#   single-cell expression dataset. Fits 1- and 2-component mixture models
#   per gene across bootstrap iterations, then selects the best-fitting
#   model for each gene based on BIC. Designed to be run from the command
#   line via Rscript.
# Usage:
#   Rscript Scripts/analysis/01_preprocessing_runFittingGMM_selection.R \
#     <input_rds> <ncores> <output_dir> <nboot>
# Arguments:
#   input_rds   - Filename of the RDS expression matrix in Data/ directory.
#   ncores      - Number of CPU cores for parallel computation.
#   output_dir  - Output directory for bootstrap results.
#   nboot       - Number of bootstrap iterations.
# Dependencies:
#   Matrix, dplyr, plyr,
#   Scripts/analysis/01_preprocessing_FMM_component_analysis_internal_boot.R
# =============================================================================

# --- Libraries ---------------------------------------------------------------

library(Matrix)
library(dplyr)

# --- Configuration -----------------------------------------------------------

source("Scripts/config.R")
source("Scripts/analysis/01_preprocessing_FMM_component_analysis_internal_boot.R")

#' Add list element names as a column
#'
#' Takes a named list of data frames and adds the list name as a
#' \code{sampleID} column to each element.
#'
#' @param mylist  Named list of data frames.
#' @return Named list of data frames, each with an added \code{sampleID} column.
names_to_column <- function(mylist) {
  mapply(function(x, y) {
    x$sampleID <- y
    return(x)
  }, mylist, names(mylist), SIMPLIFY = FALSE)
}

# --- Bootstrap GMM Fitting ---------------------------------------------------

#' Run bootstrapped GMM component evaluation
#'
#' Repeatedly fits 1- and 2-component GMMs on the expression matrix and
#' saves per-bootstrap results to disk.
#'
#' @param data_matrix  Sparse or dense expression matrix (genes x samples).
#' @param nboot  Integer, number of bootstrap iterations.
#' @param ncores  Integer, number of CPU cores for parallel fitting.
#' @param outdir  Character, output directory path.
#' @param filename  Character, base filename for output RDS files.
#' @return Invisible NULL. Results are saved to disk.
run_bootstrap_gmm <- function(data_matrix, nboot, ncores, outdir, filename) {
  for (i in seq_len(nboot)) {
    message("[*] Bootstrap iteration: ", i)
    mm_gwc <- cbind.data.frame(
      type = "GWC",
      mixture_information_criteria_for_eval(data_matrix, nc = ncores)
    )
    mm_gwc$boot <- i
    saveRDS(mm_gwc, file = file.path(outdir, paste0("test_comp_boot_", i, "_", filename)))
  }
}

# --- Model Selection ---------------------------------------------------------

#' Select best GMM model from bootstrap results
#'
#' Loads all bootstrap result files from the output directory, applies
#' separation-based fit filtering, selects the best model per gene by BIC,
#' and determines the most frequently selected model across bootstraps.
#'
#' @param outdir  Character, directory containing bootstrap result files.
#' @param nboot  Integer, number of bootstrap iterations (for file naming).
#' @param filename  Character, base filename matching the input data.
#' @return A data frame with one row per gene containing the selected model
#'   parameters and the most frequently selected model type.
select_best_model <- function(outdir, nboot, filename) {

  f <- list.files(path = outdir, recursive = FALSE,
                  pattern = "comp_boot", full.names = TRUE)

  DF <- data.frame()

  for (i in f) {
    data <- readRDS(i)
    df_means   <- ldply(data$mu, function(c) rbind(c))
    df_sds     <- ldply(data$sd, function(c) rbind(c))
    df_lambdas <- ldply(data$lambda, function(c) rbind(c))

    df <- cbind(data[, c("BIC", "sampleID", "n_comp", "boot")],
                df_means, df_sds, df_lambdas)
    DF <- rbind.data.frame(DF, df)
  }

  colnames(DF)[5:10] <- c("m1", "m2", "s1", "s2", "l1", "l2")

  # Apply fit filtering: components must be well-separated
  DF$th1 <- DF$m1 + DF$s1
  DF$pass_fit2 <- ifelse(DF$n_comp == 2 & DF$th1 < DF$m2 &
                         DF$l1 > 0.1 & DF$l2 > 0.1, TRUE, FALSE)

  DF$selection <- TRUE
  DF[which(DF$pass_fit2 == FALSE & DF$n_comp == 2), "selection"] <- FALSE

  saveRDS(DF, file = file.path(outdir, paste0("DF_allParameters_boot", nboot, "_", filename)))

  # Select best model per gene based on BIC
  res_BIC <- subset(DF, selection == TRUE) %>%
    dplyr::group_by(boot, sampleID) %>%
    dplyr::slice_min(BIC)
  res_BIC <- as.data.frame(res_BIC)

  # Determine most frequently selected model across bootstraps
  res_BIC <- res_BIC %>%
    dplyr::group_by(sampleID) %>%
    dplyr::mutate(mfs_model = names(which.max(table(n_comp))))

  selection <- res_BIC %>%
    dplyr::group_by(sampleID) %>%
    dplyr::slice(1)

  saveRDS(selection, file = file.path(outdir, paste0("ParameterSuggestions_boot", nboot, "_", filename)))

  return(as.data.frame(selection))
}

# --- Main Execution (command-line) -------------------------------------------

if (!interactive()) {
  arguments <- commandArgs(trailingOnly = TRUE)

  filename <- arguments[1]
  NCORES   <- as.integer(arguments[2])
  OUTDIR   <- arguments[3]
  nboot    <- as.integer(arguments[4])

  # Load expression data
  data <- readRDS(file = file.path("Data", filename))
  data <- data[, !names(data) == "ensembl_gene_id"]
  data[data < 1] <- 0
  m <- Matrix(as.matrix(data), sparse = TRUE)

  # Run bootstrap GMM fitting
  run_bootstrap_gmm(m, nboot = nboot, ncores = NCORES,
                    outdir = OUTDIR, filename = filename)

  # Select best models
  select_best_model(outdir = OUTDIR, nboot = nboot, filename = filename)
}

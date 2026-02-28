# =============================================================================
# Title: Test Discretization of Single-Cell Expression Data
# Description: Discretizes cells into expression classes (unimodal/bimodal)
#   based on Gaussian mixture model parameter suggestions. Bimodal cells are
#   processed with mixture-based class assignment; unimodal cells are flagged
#   for separate handling.
# =============================================================================

# --- Command-Line Arguments --------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
dataset <- as.character(args[1])

# --- Load Packages -----------------------------------------------------------
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
suppressWarnings(suppressMessages(library(Matrix)))

# --- Source Scripts -----------------------------------------------------------
source("Scripts/02_config_discretize_gaussians.R")
source("Scripts/02_config_discretize_bimodals.R")

# --- Configuration -----------------------------------------------------------
base_results_dir <- file.path("Results", dataset)
path_sce_obj <- file.path(base_results_dir, "sce.rds")
path_suggestions <- file.path(base_results_dir, "whole_transcriptome",
                              "ParameterSuggestions_boot10.rds")
path_results <- file.path(base_results_dir, "whole_transcriptome")

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

# --- Parameters --------------------------------------------------------------
assay_var <- "logcounts"
metadata_feature <- NULL
metadata_feature_value <- NULL
ncores <- 2
nboot <- 10

# --- Load Dataset ------------------------------------------------------------
sce <- readRDS(path_sce_obj)
suggestions <- readRDS(path_suggestions)
M <- assay(sce, assay_var)

# --- Set Case/Control Labels -------------------------------------------------
L <- rep("CNTR", ncol(M))
if (!is.null(metadata_feature)) {
  L[which(sce[[metadata_feature]] == metadata_feature_value)] <- "CASE"
} else {
  message("[!] Setting random labels to run discretization")
  L[sample(seq_len(length(L)), floor(length(L) / 2))] <- "CASE"
}

# --- Run Discretization ------------------------------------------------------
matched_suggestions <- suggestions[match(colnames(M), suggestions$sampleID), ]
unimodals <- which(matched_suggestions$mfs_model == 1)
bimodals <- which(matched_suggestions$mfs_model == 2)

if (length(bimodals) > 0) {
  message("[+] Run discretization - bimodals")
  M_bi <- M[, bimodals]
  L_bi <- L[bimodals]
  sugg_bi <- matched_suggestions[bimodals, ]
  sugg_bi <- split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))

  expr_bi <- reshape2::melt(M)
  colnames(expr_bi) <- c("geneID", "SampleID", "value")
  expr_bi$type <- L[expr_bi$SampleID]

  expr <- get_mixture_expr_class_bimodals_PROVA(expr_bi,
                                                sugg_bi,
                                                ne_value = 0,
                                                log_transform = FALSE,
                                                NCLASS = 7)

  outfile <- file.path(path_results, "mixture_expr_class_bimodals.rds")
  message(" -- saving results to: ", outfile)
  saveRDS(expr, file = outfile)
}

if (length(unimodals) > 0) {
  message("[+] Run discretization - unimodals")
}

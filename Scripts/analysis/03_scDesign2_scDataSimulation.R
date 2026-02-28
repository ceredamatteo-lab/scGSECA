# =============================================================================
# Title:       Single-cell data simulation using scDesign2
# Description: Fits copula-based models to real scRNA-seq count matrices
#              (Smart-seq2) and simulates new cells using scDesign2.
#              Converts simulated counts to TPM using protein-coding gene
#              lengths.
# Usage:       Source this file, then call simulate_dataset() and
#              fromCountsToTPMs() with appropriate arguments.
# =============================================================================

# --- Library Dependencies ----------------------------------------------------

library(scDesign2)
library(copula)
library(Rtsne)
library(plyr)
library(reshape2)
library(gridExtra)
library(ggpubr)
library(cowplot)
library(ggplot2)
library(Seurat)
library(factoextra)
library(ggsignif)

# --- Count-to-TPM Conversion -------------------------------------------------

#' Convert a raw count matrix to TPM using protein-coding gene lengths
#'
#' @param COUNTS  A matrix or data.frame of raw counts with genes as rows
#'   and cells as columns. Rownames must be either Ensembl IDs or gene symbols.
#' @param gene_encoding  Character string indicating the type of gene
#'   identifiers used as rownames: "ENSEMBL" or "GENE_NAME".
#' @param gene_lengths_path  Path to an RDS file containing a data.frame with
#'   columns gene_id_ensg, gene_name, and width (exonic gene length).
#' @return A data.frame with the first column being Ensembl gene IDs and the
#'   remaining columns being raw counts (filtered to protein-coding genes).
fromCountsToTPMs <- function(COUNTS, gene_encoding, gene_lengths_path) {

  map <- readRDS(gene_lengths_path)

  if (gene_encoding == "ENSEMBL") {
    intersection <- intersect(rownames(COUNTS), map$gene_id_ensg)
    COUNTS <- subset(COUNTS, rownames(COUNTS) %in% intersection)

    map <- map[which(map$gene_id_ensg %in% intersection), ]
    map <- map[match(rownames(COUNTS), map$gene_id_ensg), ]

    tpm <- countToTpm2(counts = COUNTS, effLen = map[, "width"])
    tpm <- cbind.data.frame(map$gene_id_ensg, COUNTS)

  } else if (gene_encoding == "GENE_NAME") {
    intersection <- intersect(rownames(COUNTS), map$gene_name)
    COUNTS <- subset(COUNTS, rownames(COUNTS) %in% intersection)

    map <- map[which(map$gene_name %in% intersection), ]
    map <- map[match(rownames(COUNTS), map$gene_name), ]

    tpm <- countToTpm2(counts = COUNTS, effLen = map[, "width"])
    tpm <- cbind.data.frame(map$gene_id_ensg, COUNTS)

  } else {
    stop("No valid gene_encoding. Use 'ENSEMBL' or 'GENE_NAME'.")
  }

  return(tpm)
}

# --- scDesign2 Simulation Wrapper --------------------------------------------

#' Simulate single-cell RNA-seq data from a real count matrix using scDesign2
#'
#' Fits a copula model to the input count matrix and generates a specified
#' number of simulated cells. Optionally converts the simulated counts to TPM.
#'
#' @param counts_matrix  A matrix or data.frame of raw counts (genes x cells).
#' @param n_cells_sim  Integer; number of cells to simulate (default: 3000).
#' @param ncores  Integer; number of CPU cores for model fitting (default: 2).
#' @param seed  Integer; random seed for reproducibility (default: 1).
#' @param gene_encoding  Character; gene identifier type for TPM conversion
#'   ("ENSEMBL" or "GENE_NAME"). If NULL, TPM conversion is skipped.
#' @param gene_lengths_path  Path to gene lengths RDS file (required if
#'   gene_encoding is not NULL).
#' @param output_dir  Directory to save model and simulated count RDS files.
#'   If NULL, results are not saved to disk.
#' @param dataset_label  Character; label used in output filenames
#'   (e.g., "gbm", "prostate").
#' @return A list with elements: copula_result, sim_counts, and (optionally)
#'   sim_tpm.
simulate_dataset <- function(counts_matrix,
                             n_cells_sim = 3000,
                             ncores = 2,
                             seed = 1,
                             gene_encoding = NULL,
                             gene_lengths_path = NULL,
                             output_dir = NULL,
                             dataset_label = "dataset") {

  # Assign a single cell type label (monotype simulation)
  colnames(counts_matrix) <- rep("cell", ncol(counts_matrix))

  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)

  copula_result <- fit_model_scDesign2(
    as.matrix(counts_matrix),
    "cell",
    sim_method = "copula",
    ncores = ncores
  )

  sim_counts <- simulate_count_scDesign2(
    copula_result,
    n_cells_sim,
    sim_method = "copula"
  )

  rownames(sim_counts) <- rownames(counts_matrix)

  # Optionally convert to TPM

  sim_tpm <- NULL
  if (!is.null(gene_encoding) && !is.null(gene_lengths_path)) {
    sim_tpm <- fromCountsToTPMs(sim_counts, gene_encoding, gene_lengths_path)
  }

  # Optionally save results
  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    prefix <- file.path(
      output_dir,
      paste0("scDesign2_monotype_", dataset_label, "_", n_cells_sim, "cells")
    )
    saveRDS(copula_result, file = paste0(prefix, "_copula_result.rds"))
    saveRDS(sim_counts, file = paste0(prefix, "_counts.rds"))
    if (!is.null(sim_tpm)) {
      saveRDS(sim_tpm, file = paste0(prefix, "_tpm_pc.rds"))
    }
  }

  return(list(
    copula_result = copula_result,
    sim_counts = sim_counts,
    sim_tpm = sim_tpm
  ))
}

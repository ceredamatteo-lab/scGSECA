# =============================================================================
# Create Expression Matrices for scGSECA
# =============================================================================
#
# Description:
#   Converts raw count matrices from single-cell RNA-seq datasets into
#   TPM-normalised expression matrices restricted to protein-coding genes.
#   Each dataset is read as raw counts, normalised via fromCountsToTPMs(),
#   and saved as an RDS file.
#
# Usage:
#   source("Scripts/analysis/create_expr_matr_scGSECA.R")
#
#   # Define input/output directories, then call process_dataset() for each
#   # dataset, or use process_all_datasets() with the built-in dataset table.
#
# Notes:
#   - Datasets signed with '+' are loaded as expression matrices on the
#     scGSECA repository.
#   - In file 'scGSECA/Datasets/datasets.txt' a download link is stored for
#     each dataset.  Running 'wget <link>' downloads the raw data.
#   - When no download link is provided, the dataset can be imported using
#     the scRNAseq R package.
#
# Dependencies:
#   - Scripts/R/scGSECA_general_config.R  (provides fromCountsToTPMs)
# =============================================================================

# --- Load packages -----------------------------------------------------------

library(data.table)
library(stringr)
library(R.utils)

# --- Source project configuration --------------------------------------------

source("Scripts/R/scGSECA_general_config.R")

# --- Annotation paths --------------------------------------------------------

PATH_MAP_HG19 <- "annotation/reference_hg19_GRCh37_proteincoding_lengths.rds"
PATH_MAP_GRCH38 <- "annotation/gencode_hsapiens_32.basic.annotation.full.gene_length.rds"

# --- Helper: process a single dataset ----------------------------------------

#' Process a single dataset from raw counts to TPM
#'
#' Reads a raw-count CSV, converts counts to TPM using the appropriate
#' genome annotation, and saves the result as an RDS file.
#'
#' @param input_csv  Character. Path to the raw-count CSV file.
#' @param output_rds Character. Path where the TPM RDS file will be saved.
#' @param path_map   Character. Path to the gene-length annotation RDS file
#'   (either hg19 or GRCh38).
#' @param gene_encoding Character. Gene identifier type used in the count
#'   matrix: \code{"GENE_NAME"} or \code{"ENSEMBL"}.
#' @param has_metadata Logical. If \code{TRUE}, a companion metadata file is
#'   expected (same directory, named \code{metadata.txt}).
#' @return Invisibly returns the TPM data frame.
process_dataset <- function(input_csv,
                            output_rds,
                            path_map,
                            gene_encoding = "GENE_NAME",
                            has_metadata = FALSE) {

  message("Processing: ", input_csv)
  counts <- read.csv(input_csv, header = TRUE)

  tpm <- fromCountsToTPMs(counts, path_map, gene_encoding = gene_encoding)
  colnames(tpm)[1] <- "ensembl_gene_id"

  saveRDS(tpm, output_rds)
  message("Saved: ", output_rds)

  invisible(tpm)
}

# --- Dataset table -----------------------------------------------------------

#' Build the table of datasets to process
#'
#' Returns a data frame where each row defines one dataset with all
#' parameters needed by \code{process_dataset()}.
#'
#' @param input_dir  Character. Base directory containing per-dataset
#'   subdirectories with \code{raw_counts.csv} files.
#' @param output_dir Character. Directory where TPM RDS files are written.
#' @return A data frame with columns: dataset_id, accession, input_csv,
#'   output_rds, path_map, gene_encoding, has_metadata.
build_dataset_table <- function(input_dir, output_dir) {

  datasets <- data.frame(
    dataset_id    = c("gbm", "tonsil", "embryo1", "LNCaP", "embryo4",
                      "pancreas2", "embryo3", "embryo2", "brain", "PBMC",
                      "pancreas1", "embryo5"),
    accession     = c("GSE84465", "SRA275902", "E-MTAB-3929", "GSE99795",
                      "GSE93593", "GSE81547", "E-MTAB-6819", "GSE136447",
                      "GSE104276", "GSE132044", "E-MTAB-5061", "E-MTAB-6678"),
    genome        = c("hg19", "hg19", "hg19", "hg19", "hg19", "hg19",
                      "GRCh38", "GRCh38", "hg19", "GRCh38", "hg19", "GRCh38"),
    gene_encoding = c("GENE_NAME", "GENE_NAME", "GENE_NAME", "ENSEMBL",
                      "GENE_NAME", "GENE_NAME", "ENSEMBL", "ENSEMBL",
                      "GENE_NAME", "ENSEMBL", "ENSEMBL", "ENSEMBL"),
    output_suffix = c("gbm_TPM_proteincoding.rds",
                      "tonsil_TPM_proteincoding.rds",
                      "embryo1_TPM_proteincoding.rds",
                      "LNCaP_TPM_proteincoding.rds",
                      "embryo4_TPM_proteincoding.rds",
                      "pancreas2_TPM_proteincoding.rds",
                      "embryo3_QCpass_TPM_proteincoding.rds",
                      "embryo2_TPM_proteincoding.rds",
                      "brain_TPM_proteincoding.rds",
                      "PBMC_smarts2_TPM_proteincoding.rds",
                      "pancreas1_QCpass_TPM_proteincoding.rds",
                      "embryo5_TPM_proteincoding.rds"),
    has_metadata  = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
                      TRUE, FALSE, TRUE, FALSE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )

  datasets$input_csv <- file.path(input_dir, datasets$accession,
                                  "raw_counts.csv")
  datasets$output_rds <- file.path(output_dir, datasets$output_suffix)
  datasets$path_map <- ifelse(datasets$genome == "hg19",
                              PATH_MAP_HG19, PATH_MAP_GRCH38)

  datasets
}

# --- Process all datasets ----------------------------------------------------

#' Process all datasets listed in the dataset table
#'
#' Iterates over the rows returned by \code{build_dataset_table()} and
#' calls \code{process_dataset()} for each one.
#'
#' @param input_dir  Character. Base directory containing raw-count files.
#' @param output_dir Character. Directory for output TPM RDS files.
#' @return Invisibly returns the dataset table.
process_all_datasets <- function(input_dir, output_dir) {

  datasets <- build_dataset_table(input_dir, output_dir)

  for (i in seq_len(nrow(datasets))) {
    ds <- datasets[i, ]
    process_dataset(
      input_csv     = ds$input_csv,
      output_rds    = ds$output_rds,
      path_map      = ds$path_map,
      gene_encoding = ds$gene_encoding,
      has_metadata  = ds$has_metadata
    )
  }

  invisible(datasets)
}

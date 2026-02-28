# =============================================================================
# Title:       Normalize scRNA-seq datasets to TPM
# Description: Provides functions to convert raw count matrices to
#              Transcripts Per Million (TPM) using protein-coding gene lengths
#              derived from a GTF annotation. Used as a preprocessing step
#              for the scGSECA pipeline.
# Usage:       Source this file, then call fromCountsToTPMs() with a count
#              matrix and gene length reference.
# =============================================================================

# --- Count-to-TPM Conversion (core) ------------------------------------------

#' Convert raw counts to TPM (Transcripts Per Million)
#'
#' Computes TPM values column-wise using log-space arithmetic for numerical
#' stability.
#'
#' @param counts  A numeric matrix of raw counts (genes x cells/samples).
#' @param effLen  A numeric vector of effective gene lengths (one per row of
#'   counts).
#' @return A numeric matrix of TPM values with the same dimensions as counts.
countToTpm2 <- function(counts, effLen) {
  tpms <- apply(counts, 2,
    function(x, y) {
      rate <- log(x) - log(y)
      denom <- log(sum(exp(rate), na.rm = TRUE))
      c <- exp(rate - denom + log(1e6))
      return(c)
    },
    y = effLen
  )
  return(tpms)
}

# --- Count-to-TPM with Gene Mapping ------------------------------------------

#' Convert a raw count matrix to TPM using protein-coding gene lengths
#'
#' Reads a gene length reference file, intersects genes with the count matrix,
#' computes TPM, and prepends the Ensembl gene ID column.
#'
#' @param COUNTS  A matrix or data.frame of raw counts with genes as rows.
#'   Rownames must be either Ensembl IDs or gene symbols.
#' @param gene_encoding  Character; "ENSEMBL" if rownames are Ensembl gene IDs,
#'   "GENE_NAME" if rownames are gene symbols.
#' @param gene_lengths_path  Path to an RDS file containing a data.frame with
#'   columns gene_id_ensg, gene_name, and width.
#' @return A data.frame with the first column (gene_id_ensg) containing Ensembl
#'   IDs and remaining columns containing TPM values for protein-coding genes.
fromCountsToTPMs <- function(COUNTS, gene_encoding, gene_lengths_path) {

  map <- readRDS(gene_lengths_path)

  if (gene_encoding == "ENSEMBL") {
    intersection <- intersect(rownames(COUNTS), map$gene_id_ensg)
    COUNTS <- subset(COUNTS, rownames(COUNTS) %in% intersection)

    map <- map[which(map$gene_id_ensg %in% intersection), ]
    map <- map[match(rownames(COUNTS), map$gene_id_ensg), ]

    tpm <- countToTpm2(counts = COUNTS, effLen = map[, "width"])
    tpm <- cbind.data.frame(map$gene_id_ensg, tpm)

  } else if (gene_encoding == "GENE_NAME") {
    intersection <- intersect(rownames(COUNTS), map$gene_name)
    COUNTS <- subset(COUNTS, rownames(COUNTS) %in% intersection)

    map <- map[which(map$gene_name %in% intersection), ]
    map <- map[match(rownames(COUNTS), map$gene_name), ]

    tpm <- countToTpm2(counts = COUNTS, effLen = map[, "width"])
    tpm <- cbind.data.frame(map$gene_id_ensg, tpm)

  } else {
    stop("No valid gene_encoding. Use 'ENSEMBL' or 'GENE_NAME'.")
  }

  return(tpm)
}

# --- Batch Normalization Wrapper ----------------------------------------------

#' Normalize a named list of datasets to TPM and save results
#'
#' Convenience function to process multiple datasets. Each entry in the list
#' should be a list with elements: counts (matrix), encoding ("ENSEMBL" or
#' "GENE_NAME"), and output_path (where to save the RDS).
#'
#' @param datasets  A named list of lists, each containing:
#'   \describe{
#'     \item{counts}{A count matrix (genes x cells).}
#'     \item{encoding}{Character; "ENSEMBL" or "GENE_NAME".}
#'     \item{output_path}{Character; file path for saving the TPM RDS.}
#'   }
#' @param gene_lengths_path  Path to the gene lengths RDS file.
#' @return A named list of TPM data.frames (invisibly).
normalize_datasets <- function(datasets, gene_lengths_path) {
  results <- list()

  for (name in names(datasets)) {
    ds <- datasets[[name]]
    message("[*] Normalizing: ", name)

    tpm <- fromCountsToTPMs(ds$counts, ds$encoding, gene_lengths_path)
    colnames(tpm)[1] <- "ensembl_gene_id"

    if (!is.null(ds$output_path)) {
      saveRDS(tpm, ds$output_path)
      message("    Saved to: ", ds$output_path)
    }

    results[[name]] <- tpm
  }

  invisible(results)
}

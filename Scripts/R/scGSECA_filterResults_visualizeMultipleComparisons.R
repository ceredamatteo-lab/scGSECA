# =============================================================================
# scGSECA Result Filtering and Multiple Comparison Visualization
# =============================================================================
#
# Functions for selecting Altered Gene Sets (AGS) from scGSECA results using
# either the Jenks natural breaks classification or an Association Score (AS)
# threshold, and for visualizing results across multiple comparisons as a
# clustered heatmap.
#
# Usage:
#   source("Scripts/R/scGSECA_filterResults_visualizeMultipleComparisons.R")
#
# =============================================================================

# --- Dependencies ------------------------------------------------------------

library(BAMMtools)
library(ggplot2)
library(ComplexHeatmap)

# --- Jenks Classification Functions ------------------------------------------

#' Find the Jenks break point in cumulative AS values
#'
#' @param x A data frame with columns 'cumulative' and 'combination'.
#' @return The combination index at the Jenks break.
find.jenks <- function(x) {
  d <- getJenksBreaks(-log10(x$cumulative), 3, subset = NULL)[2]
  point <- subset(x, -log10(x$cumulative) <= d)[1, "combination"]
  return(point)
}

#' Find a specific Jenks break in cumulative AS values
#'
#' @param x A data frame with columns 'cumulative' and 'combination'.
#' @param n Number of Jenks classes.
#' @param k Index of the break to return.
#' @return The combination index at the k-th Jenks break.
find.jenks_Splits <- function(x, n, k) {
  d <- getJenksBreaks(-log10(x$cumulative), n, subset = NULL)[k]
  point <- subset(x, -log10(x$cumulative) <= d)[1, "combination"]
  return(point)
}

# --- Cumulative AS Computation -----------------------------------------------

#' Compute cumulative Association Scores
#'
#' Sorts gene sets by AS, filters to AS <= 0.01, replaces zero AS values with
#' the minimum non-zero value, and computes the cumulative sum.
#'
#' @param res A data frame with at least a 'gene_set' and 'AS' column.
#' @return The input data frame augmented with 'combination' and 'cumulative' columns.
cumulateAS <- function(res) {
  res <- res[order(res$AS), ]
  res <- subset(res, AS <= 0.01)
  res$AS2 <- res$AS
  if (any(res$AS == 0)) {
    res$AS2[res$AS == 0] <- min(res$AS[res$AS != 0])
  }
  res$combination <- 1:nrow(res)
  res$cumulative <- cumsum(res$AS2)
  return(res)
}

# --- Altered Gene Set Selection ----------------------------------------------

#' Select Altered Gene Sets (AGS) from scGSECA results
#'
#' Applies either Jenks natural breaks or an AS threshold to identify the
#' most relevant gene sets from each comparison. Optionally filters by
#' empirical p-value (PEMP) and Success Rate (SR) before selection.
#'
#' @param scGSECAresults A named list of scGSECA result objects (each with a
#'   'gseca' slot containing gene_set, AS, p.emp, sr columns).
#' @param method Selection method: "Jenks" or "ASthr".
#' @param SR Success Rate threshold (NULL to skip filtering).
#' @param PEMP Empirical p-value threshold (NULL to skip filtering).
#' @param OUTDIR Output directory (currently unused, reserved for future use).
#' @return A list with elements:
#'   \item{results}{Named list of filtered result data frames.}
#'   \item{plots}{List of ggplot objects showing cumulative AS with cutoff.}
selectAGS <- function(scGSECAresults, method,
                      SR = NULL, PEMP = NULL, OUTDIR = NULL) {
  if (!method %in% c("Jenks", "ASthr")) {
    stop("Invalid method. Must be 'Jenks' or 'ASthr'.")
  }

  RES <- list()
  plot_list <- list()

  for (i in seq_along(scGSECAresults)) {
    message(names(scGSECAresults)[i])

    if (is.null(PEMP)) PEMP <- 1
    if (is.null(SR)) SR <- 0

    message(paste0("Filters: Pemp = ", PEMP, ", SR = ", SR))

    scGSECAresults[[i]]$gseca <- subset(
      scGSECAresults[[i]]$gseca,
      p.emp <= PEMP & sr >= SR
    )

    res <- unique(scGSECAresults[[i]]$gseca[, c("gene_set", "AS")])
    res <- cumulateAS(res)

    if (method == "Jenks") {
      ngs <- ifelse(max(res$combination) >= 500, max(res$combination), 500)
      relevant_results <- find.jenks_Splits(
        res,
        n = as.integer(ngs / 500) + 2,
        k = as.integer(ngs / 500) + 1
      )
      message(paste0("n Jenks method relevant AGSs: ", relevant_results))

      plot_list[[i]] <- local({
        ggplot(res, aes(x = combination, y = -log10(cumulative))) +
          geom_point(size = 3, color = "royalblue") +
          theme_minimal() +
          geom_vline(xintercept = as.integer(relevant_results), col = "red") +
          labs(title = names(scGSECAresults)[i]) +
          xlab("AGS ranking") +
          ylab("-log10(AS cumulative)")
      })

      res <- res[1:as.integer(relevant_results), ]
    } else {
      message(paste0("n ASthr 0.01 relevant AGSs: ", max(res$combination)))

      plot_list[[i]] <- local({
        ggplot(res, aes(x = combination, y = -log10(cumulative))) +
          geom_point(size = 3, color = "royalblue") +
          theme_minimal() +
          labs(title = names(scGSECAresults)[i]) +
          xlab("AGS ranking") +
          ylab("-log10(AS cumulative)")
      })
    }

    RES[[i]] <- res
  }

  names(RES) <- names(scGSECAresults)
  return(list(results = RES, plots = plot_list))
}

# --- Multiple Comparison Heatmap ---------------------------------------------

#' Plot a clustered heatmap of scGSECA results across multiple comparisons
#'
#' Produces a ComplexHeatmap heatmap of -log10(AS) values, with AGS ranking
#' numbers displayed in each cell. Supports both vertical and horizontal
#' orientations.
#'
#' @param filtered_results Output from selectAGS().
#' @param NTOP Number of top gene sets to include per comparison (NULL for all).
#' @param orientation Heatmap orientation: "V" (vertical) or "H" (horizontal).
#' @return A drawn ComplexHeatmap object.
plotResults_scGSECAcomparisons <- function(filtered_results,
                                           NTOP = NULL,
                                           orientation = "V") {
  # Extract AS values
  if (is.null(NTOP)) {
    to_plot <- lapply(filtered_results$results, function(x) x[, c("gene_set", "AS")])
  } else {
    to_plot <- lapply(filtered_results$results, function(x) {
      head(x[, c("gene_set", "AS")], n = NTOP)
    })
  }
  names(to_plot) <- names(filtered_results$results)
  to_plot_m <- melt(to_plot)

  nm_rows <- unique(to_plot_m$gene_set)
  nm_cols <- unique(to_plot_m$L1)
  m <- matrix(
    data = NA, nrow = length(nm_rows), ncol = length(nm_cols),
    dimnames = list(nm_rows, nm_cols)
  )

  for (i in nm_rows) {
    for (j in nm_cols) {
      m_ij <- to_plot_m[which(to_plot_m$gene_set == i & to_plot_m$L1 == j), "value"]
      if (length(m_ij) != 0) m[i, j] <- m_ij
    }
  }

  # Extract ranking values
  to_rank <- lapply(filtered_results$results, function(x) x[, c("gene_set", "combination")])
  names(to_rank) <- names(filtered_results$results)
  to_rank_m <- melt(to_rank)

  nm_rows <- unique(to_rank_m$gene_set)
  nm_cols <- unique(to_rank_m$L1)
  r <- matrix(
    data = NA, nrow = length(nm_rows), ncol = length(nm_cols),
    dimnames = list(nm_rows, nm_cols)
  )

  for (i in nm_rows) {
    for (j in nm_cols) {
      r_ij <- to_rank_m[which(to_rank_m$gene_set == i & to_rank_m$L1 == j), "value"]
      if (length(r_ij) != 0) r[i, j] <- r_ij
    }
  }

  # Prepare -log10(AS) matrix for heatmap
  m_cluster <- -log10(m)
  m_cluster[is.na(m_cluster)] <- 0
  m_cluster[!is.finite(m_cluster)] <- max(m_cluster[is.finite(m_cluster)], na.rm = TRUE) + 1

  # Color scale
  color_matrix <- colorRamp2(
    breaks = c(0, seq(1, max(m_cluster), length.out = 20)),
    colors = c("white", viridis::viridis(20, option = "G", direction = -1))
  )

  # Align ranking matrix rows with AS matrix

  r_cluster <- r[rownames(r) %in% rownames(m_cluster), , drop = FALSE]
  r_cluster <- as.data.frame(r_cluster)
  r_cluster <- r_cluster[order(match(rownames(r_cluster), rownames(m_cluster))), , drop = FALSE]

  if (!all(rownames(r_cluster) == rownames(m_cluster))) {
    stop("Row name mismatch between AS and ranking matrices.")
  }

  # Build heatmap
  if (orientation == "V") {
    h_cluster_rank <- Heatmap(
      m_cluster,
      col = color_matrix,
      cluster_rows = TRUE, cluster_column_slices = TRUE, cluster_columns = TRUE,
      show_row_dend = FALSE, row_title = NULL,
      row_names_gp = gpar(fontsize = 10), row_names_side = "left",
      column_names_gp = gpar(fontsize = 10),
      width = ncol(m_cluster) * unit(5, "mm"),
      height = nrow(m_cluster) * unit(5, "mm"),
      column_names_rot = 45, border = TRUE, na_col = "white",
      name = "-log10 AS", column_title_gp = gpar(fontsize = 8),
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(
          sprintf("%i", r_cluster[i, j]), x, y,
          gp = gpar(fontsize = 8, col = ifelse(r_cluster[i, j] > 10, "black", "white"))
        )
      }
    )
  } else if (orientation == "H") {
    m_cluster <- t(m_cluster)
    r_cluster <- t(r_cluster)

    h_cluster_rank <- Heatmap(
      m_cluster,
      col = color_matrix,
      cluster_rows = TRUE, cluster_column_slices = TRUE, cluster_columns = TRUE,
      show_row_dend = FALSE, column_dend_side = "bottom", row_title = NULL,
      row_names_gp = gpar(fontsize = 10), row_names_side = "left",
      column_names_gp = gpar(fontsize = 10), column_names_side = "top",
      width = ncol(m_cluster) * unit(5, "mm"),
      height = nrow(m_cluster) * unit(5, "mm"),
      column_names_rot = 45, border = TRUE, na_col = "white",
      name = "-log10 AS", column_title_gp = gpar(fontsize = 8),
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(
          sprintf("%i", r_cluster[i, j]), x, y,
          gp = gpar(fontsize = 8, col = ifelse(r_cluster[i, j] > 10, "black", "white"))
        )
      }
    )
  } else {
    stop("Invalid orientation. Use 'V' (vertical) or 'H' (horizontal).")
  }

  ComplexHeatmap::draw(h_cluster_rank, heatmap_legend_side = "bottom")
}

# =============================================================================
# scGSECA - Dimensionality Reduction and Clustering
# =============================================================================
#
# Provides functions for variance modeling, dimensionality reduction (PCA,
# t-SNE, UMAP), and cell clustering (SNN graph-based, k-means) used in the
# scGSECA pipeline.
#
# Dependencies: Rtsne, scran, uwot, igraph
# =============================================================================

# --- Libraries ---------------------------------------------------------------

library(Rtsne)
library(scran)
library(uwot)
library(igraph)

# --- Variance Modeling -------------------------------------------------------

#' Model gene variance and select highly variable genes
#'
#' Fits a mean-variance trend using \code{scran::modelGeneVar} and flags the
#' top \code{n_hvg} genes whose biological variance exceeds the technical
#' component as highly variable genes (HVGs).
#'
#' @param m A numeric matrix (genes x cells) of log-normalised expression
#'   values suitable for \code{scran::modelGeneVar}.
#' @param n_hvg Integer. Number of highly variable genes to select.
#'   Default: 2000.
#'
#' @return A \code{DataFrame} (from \code{scran::modelGeneVar}) sorted by
#'   decreasing biological variance, with an added logical column \code{hvg}
#'   indicating the selected highly variable genes.
modelVariance <- function(m, n_hvg = 2000) {
  model_var <- scran::modelGeneVar(m)
  model_var <- model_var[order(model_var$bio, decreasing = TRUE), ]
  model_var$hvg <- FALSE
  model_var$hvg[which(model_var$total > model_var$tech)[1:n_hvg]] <- TRUE

  return(model_var)
}

# --- Dimensionality Reduction ------------------------------------------------

#' Run PCA on a matrix
#'
#' Performs principal component analysis via \code{prcomp} (centred, unscaled)
#' and returns the first \code{n_pcs} rotation vectors (loadings).
#'
#' @param m A numeric matrix (genes x cells).
#' @param n_pcs Integer. Number of principal components to retain. Default: 2.
#'
#' @return A data.frame with \code{n_pcs} columns (PC1, PC2, ...) and one row
#'   per cell.
getPCA <- function(m, n_pcs = 2) {
  pca <- prcomp(m, scale. = FALSE, center = TRUE)
  m_pca <- as.data.frame(pca$rotation[, 1:n_pcs])

  return(m_pca)
}

#' Run t-SNE on a matrix
#'
#' Computes a t-SNE embedding via \code{Rtsne::Rtsne} with an initial PCA
#' step.
#'
#' @param m A numeric matrix (genes x cells).
#' @param perplexity Numeric. Perplexity parameter for t-SNE. Default: 10.
#' @param n_pcs Integer. Number of initial PCA dimensions. Default: 50.
#' @param return_obj Logical. If \code{TRUE}, return the full Rtsne object
#'   instead of just the embedding coordinates. Default: FALSE.
#' @param ... Additional arguments passed to \code{Rtsne::Rtsne}.
#'
#' @return If \code{return_obj = FALSE} (default), a data.frame with two
#'   columns (the t-SNE coordinates) and cell names as row names. If
#'   \code{return_obj = TRUE}, the full \code{Rtsne} result object.
getTSNE <- function(m,
                    perplexity = 10,
                    n_pcs = 50,
                    return_obj = FALSE,
                    ...) {
  tsne_obj <- Rtsne::Rtsne(t(m),
                            perplexity = perplexity,
                            pca = TRUE,
                            initial_dims = n_pcs)
  if (return_obj) {
    return(tsne_obj)
  } else {
    m_tsne <- tsne_obj$Y
    rownames(m_tsne) <- colnames(m)
    m_tsne <- as.data.frame(m_tsne)

    return(m_tsne)
  }
}

#' Run UMAP on a matrix
#'
#' Computes a UMAP embedding via \code{uwot::umap} with an initial PCA step.
#'
#' @param m A numeric matrix (genes x cells).
#' @param n_pcs Integer. Number of PCA dimensions used as input. Default: 50.
#' @param ... Additional arguments passed to \code{uwot::umap}.
#'
#' @return A data.frame with two columns (the UMAP coordinates) and cell names
#'   as row names.
getUMAP <- function(m,
                    n_pcs = 50,
                    ...) {
  m_umap <- uwot::umap(t(m),
                        pca = n_pcs,
                        ...)
  rownames(m_umap) <- colnames(m)
  m_umap <- as.data.frame(m_umap)

  return(m_umap)
}

# --- Clustering --------------------------------------------------------------

#' Cluster cells using graph-based and/or k-means methods
#'
#' Builds a shared nearest-neighbour (SNN) graph and/or runs k-means
#' clustering on the input expression matrix. Multiple methods can be
#' requested simultaneously.
#'
#' @param m A numeric matrix (genes x cells).
#' @param method Character vector specifying clustering methods. One or both
#'   of \code{"snn_graph"} and \code{"kmeans"}. Default: both.
#' @param igraph_clustering Character. Name of the igraph community-detection
#'   function to apply to the SNN graph (e.g. \code{"cluster_louvain"},
#'   \code{"cluster_walktrap"}). Default: \code{"cluster_louvain"}.
#' @param k_neighbors Integer. Number of nearest neighbours for SNN graph
#'   construction. Default: 10.
#' @param n_centers Integer. Number of centres for k-means. Default: 5.
#'
#' @return A named list of cluster assignment vectors. Each element is a named
#'   integer vector (cell names as names) keyed by clustering method, e.g.
#'   \code{"snn_graph_louvain"} or \code{"kmeans"}.
clusterCells <- function(m,
                         method = c("snn_graph", "kmeans"),
                         igraph_clustering = "cluster_louvain",
                         k_neighbors = 10,
                         n_centers = 5) {
  clust <- list()

  if ("snn_graph" %in% method) {
    # Graph-based clustering via SNN + igraph community detection
    snn_graph <- scran::buildSNNGraph(x = m, k = k_neighbors)
    clust_snn_graph <- eval(parse(text = paste0("igraph::",
                                                igraph_clustering,
                                                "(snn_graph)$membership")))
    names(clust_snn_graph) <- colnames(m)
    clust[[paste0("snn_graph_", gsub("cluster_", "", igraph_clustering))]] <- clust_snn_graph
  }

  if ("kmeans" %in% method) {
    # K-means clustering
    clust_kmeans <- kmeans(t(m), centers = n_centers)
    clust[["kmeans"]] <- clust_kmeans$cluster
  }

  return(clust)
}

#
# Dimensionality reduction and clustering
#
# RESOURCES ====
library(Rtsne)
library(scran)
library(uwot)
library(igraph)

# VARIANCE MODELING ====
modelVariance <- function(m
                          , n_hvg = 2000) 
{
  model_var <- scran::modelGeneVar(m)
  model_var <- model_var[order(model_var$bio,decreasing = T),]
  model_var$hvg <- FALSE
  model_var$hvg[which(model_var$total>model_var$tech)[1:n_hvg]] <- TRUE
  
  return(model_var)
}

# DIMENSIONALITY REDUCTION ====
# Run PCA on discretized matrix
getPCA <- function(m, n_pcs=2) 
{
  pca   <- prcomp(m, scale. = F, center = T)
  m_pca <- as.data.frame(pca$rotation[,1:n_pcs])
  return(m_pca)
}

# Run t-SNE on discretized matrix
getTSNE <- function(m
                    , perplexity = 10
                    , n_pcs = 50
                    , return_obj = F
                    , ...)
{
  tsne_obj <-  Rtsne::Rtsne(t(m)
                            , perplexity = perplexity
                            , pca = T
                            , initial_dims = n_pcs)
  if(return_obj) {
    return(tsne_obj)
  } else {
    m_tsne <- tsne_obj$Y
    rownames(m_tsne) <- colnames(m)
    m_tsne <- as.data.frame(m_tsne)
    return(m_tsne)
  }
}

# Run UMAP on discretized matrix
getUMAP <- function(m
                    , n_pcs = 50
                    , ...) 
{
  m_umap <- uwot::umap(t(m)
                       , pca = n_pcs
                       , ...)
  rownames(m_umap) <- colnames(m)
  m_umap <- as.data.frame(m_umap)
  return(m_umap)
}

# CLUSTERING ====
clusterCells <- function(m
                         , method=c("snn_graph","kmeans")
                         , igraph_clustering="cluster_louvain"
                         , k_neighbors = 10
                         , n_centers = 5) 
{
  clust <- list()
  if("snn_graph"%in%method) {
    # Graph-based clustering
    snn_graph <- scran::buildSNNGraph(x=m, k = k_neighbors)
    clust_snn_graph <- eval(parse(text = paste0("igraph::"
                                                ,igraph_clustering
                                                ,"(snn_graph)$membership")))
    names(clust_snn_graph) <- colnames(m)
    clust[[paste0("snn_graph_",gsub("cluster_","",igraph_clustering))]] <- clust_snn_graph
  }
  if("kmeans"%in%method) {
    # K-means clustering
    clust_kmeans <- kmeans(t(m), centers = n_centers)
    clust[["kmeans"]] <- clust_kmeans$cluster
  }
  return(clust)
}

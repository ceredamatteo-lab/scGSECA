library(BAMMtools)
library(ggplot2)
library(ComplexHeatmap)

find.jenks = function(x){
  d=getJenksBreaks(-log10(x$cumulative), 3, subset = NULL)[2]
  point = subset(x, -log10(x$cumulative) <= d)[1, 'combination']
  return(point)}

find.jenks_Splits = function(x, n, k){
  d=getJenksBreaks(-log10(x$cumulative), n, subset = NULL)[k]
  point = subset(x, -log10(x$cumulative) <= d)[1, 'combination']
  return(point)}

cumulateAS = function(res){
  res <- res[order(res$AS),]
  res = subset(res, AS<=0.01)
  res$AS2 = res$AS
  if(any(res$AS==0)){
    res$AS2[res$AS==0] <- min(res$AS[res$AS!=0])}
  res$combination=1:nrow(res)
  res$cumulative = cumsum(res$AS2)
  return(res)
  }

selectAGS = function(scGSECAresults,
                     method,
                     SR = NULL,
                     PEMP = NULL,
                     OUTDIR = NULL){
  if (!(method)%in%c('Jenks', 'ASthr')){
    stop("Wrong method. Method can be only: Jenks or ASthr")}
  RES=list()
  plot=list()
  for (i in 1:length(scGSECAresults)) {
    print(names(scGSECAresults)[i])
    
    if(is.null(PEMP)){PEMP=1}
    if(is.null(SR)){SR=0}
    
    print(paste0('Filters: Pemp = ', PEMP, ', SR = ', SR))
    
    scGSECAresults[[i]]$gseca = subset(scGSECAresults[[i]]$gseca, p.emp<=PEMP&sr>=SR)
    
    res <- unique(scGSECAresults[[i]]$gseca[,c("gene_set","AS")]) 
    res <- cumulateAS(res) 
    if(method=='Jenks'){
      ngs = ifelse((max(res$combination) >= 500), yes = max(res$combination), no = 500)
      relevant_results = find.jenks_Splits(res, n=as.integer(ngs/500)+2 , k = as.integer(ngs/500)+1 )
      print(paste0('n Jenks method relevant AGSs: ',relevant_results))
      
      plot[[i]] =  local({
        local_i <- i
        p = ggplot(res, aes(x=combination, y = -log10(cumulative)))+geom_point(size=3, color='royalblue')+theme_minimal()+
          geom_vline(xintercept = as.integer(relevant_results), col='red' )+labs(title = names(scGSECAresults)[i])+
          xlab('AGS ranking')+ylab('-log10(AScumulative)')})
      
      # p = print(ggplot(res, aes(x=combination, y = -log10(res$cumulative)))+geom_point(size=3, color='royalblue')+theme_minimal()+
      #   geom_vline(xintercept = as.integer(relevant_results), col='red' )+labs(title = names(scGSECAresults)[i])+
      #   xlab('AGS ranking')+ylab('-log10(AScumulative)'))
      res = res[1:as.integer(relevant_results),]
      
    }
    else {
      print(paste0('n ASthr 0.01 relevant AGSs: ', max(res$combination)))
      plot[[i]] =  local({
        local_i <- i
        p = ggplot(res, aes(x=combination, y = -log10(cumulative)))+geom_point(size=3, color='royalblue')+theme_minimal()+
          geom_vline(xintercept = as.integer(relevant_results), col='red' )+labs(title = names(scGSECAresults)[i])+
          xlab('AGS ranking')+ylab('-log10(AScumulative)')})
    }
    
    RES[[i]] = res
  }
  
  names(RES) = names(scGSECAresults)
  
  return(list('results' = RES, 'plots' = plot ))
}
#function to plot multiple comparisons 
plotResults_scGSECAcomparisons = function(filtered_results, NTOP=NULL, orientation = 'V'){
  if(is.null(NTOP)){
    to_plot= lapply(filtered_results$results, function(x) {x = x[,c('gene_set', 'AS')]})
  }else{to_plot <- lapply(filtered_results$results, function(x) head(x[,c('gene_set', 'AS')], n=NTOP))}
  names(to_plot) = names(filtered_results$results)
  to_plot_m <- melt(to_plot)
  nm_rows   <- unique(to_plot_m$gene_set)
  nm_cols   <- unique(to_plot_m$L1)
  m <- matrix(data = NA
              , nrow = length(nm_rows)
              , ncol = length(nm_cols)
              , dimnames = list(nm_rows,nm_cols))
  
  for(i in nm_rows) {
    for(j in nm_cols) {
      message(" -- ", i, " - ", j)
      m_ij <- to_plot_m[which(to_plot_m$gene_set==i & to_plot_m$L1==j),"value"]
      if(length(m_ij)!=0) m[i,j] <- (m_ij)
    }
  }
  
  
  #ranking
  to_rank <- lapply(filtered_results$results, function(x) x[,c('gene_set', 'combination')])
  names(to_rank) = names(filtered_results$results)
  to_rank_m <- melt(to_rank)
  nm_rows   <- unique(to_rank_m$gene_set)
  nm_cols   <- unique(to_rank_m$L1)
  r <- matrix(data = NA
              , nrow = length(nm_rows)
              , ncol = length(nm_cols)
              , dimnames = list(nm_rows,nm_cols))
  
  for(i in nm_rows) {
    for(j in nm_cols) {
      message(" -- ", i, " - ", j)
      r_ij <- to_rank_m[which(to_rank_m$gene_set==i & to_rank_m$L1==j),"value"]
      if(length(r_ij)!=0) r[i,j] <- (r_ij)
    }
  }
  
  #prep for clustering
  m_cluster = m
  m_cluster = -log10(m_cluster)
  m_cluster[is.na(m_cluster)] <-0 
  m_cluster[!(is.finite(m_cluster))] <- max(m_cluster[is.finite(m_cluster)], na.rm=T)+1
  
  
  colori_matrix = colorRamp2(breaks = c(0, seq(1,max(m_cluster), length.out = 20)), colors = c('white', viridis::viridis(20, option = 'G', direction = -1)))
  
  r_cluster = r[rownames(r)%in%rownames(m_cluster),]
  r_cluster = as.data.frame(r_cluster)
  r_cluster = r_cluster[order(match(rownames(r_cluster),rownames(m_cluster))),,drop=F]
  if(all(rownames(r_cluster)==rownames(m_cluster))){
    
    if(orientation=='V'){h_cluster_rank = Heatmap(m_cluster
                                                  , col = colori_matrix 
                                                  , cluster_rows = T
                                                  , cluster_column_slices = T
                                                  , cluster_columns = T
                                                  , show_row_dend = F
                                                  , row_title = NULL
                                                  , row_names_gp = gpar(fontsize=10)
                                                  , row_names_side = 'left'
                                                  , column_names_gp = gpar(fontsize=10)
                                                  , width = ncol((m_cluster))*unit(5, "mm")
                                                  , height = nrow((m_cluster))*unit(5, "mm")
                                                  , column_names_rot = 45
                                                  , border = T
                                                  , na_col = "white"
                                                  , name = "-log10 AS"
                                                  , column_title_gp = gpar(fontsize=8)
                                                  , cell_fun = function(j, i, x, y, width, height, fill) {
                                                    grid.text(sprintf("%i", r_cluster[i, j]), x, y, gp = gpar(fontsize = 8, col=ifelse(r_cluster[i, j]>10, 'black', 'white')))})
    } else if(orientation=='H'){
      m_cluster = t(m_cluster)
      r_cluster = t(r_cluster)
      
      h_cluster_rank = Heatmap(m_cluster
                               , col = colori_matrix 
                               , cluster_rows = T
                               , cluster_column_slices = T
                               , cluster_columns = T
                               , show_row_dend = F
                               , column_dend_side = 'bottom'
                               , row_title = NULL
                               , row_names_gp = gpar(fontsize=10)
                               , row_names_side = 'left'
                               , column_names_gp = gpar(fontsize=10)
                               , column_names_side = 'top'
                               , width = ncol((m_cluster))*unit(5, "mm")
                               , height = nrow((m_cluster))*unit(5, "mm")
                               , column_names_rot = 45
                               , border = T
                               , na_col = "white"
                               , name = "-log10 AS"
                               , column_title_gp = gpar(fontsize=8)
                               , cell_fun = function(j, i, x, y, width, height, fill) {
                                 grid.text(sprintf("%i", r_cluster[i, j]), x, y, gp = gpar(fontsize = 8, col=ifelse(r_cluster[i, j]>10, 'black', 'white')))})
     
      
    } else stop('Invalid orientation! V vertical or H horizontal')
    } else stop('Something went wrong!')
  
  return( h_cluster_rank = ComplexHeatmap::draw(h_cluster_rank, heatmap_legend_side = "bottom"))
}



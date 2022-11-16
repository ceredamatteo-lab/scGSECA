# Resources ==========
library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(plyr)

#embryo4 ==========
# RESULTS = '/Volumes/Dexter/REALDATA_analysis/GSE93593/contrast_res.go_neurogenesis.groups_nsim10.rds' #in scratchnet/cgb_epi/scGSECA/Results/GSE93593/...
# RESULTS = '/hpcnfs/data/cgb_epi/scGSECA/Results/GSE136447/protein_coding/contrast_res.c5_bp_v6_0_symbols.cell_type_ch1.rds'
RESULTS = '/hpcnfs/data/cgb_epi/scGSECA/Results/GSE136447/protein_coding/contrast_res.go_developmental_process.cell_type_ch1.rds'
#Jenks_method ========
library(BAMMtools)
find.jenks = function(x){
  d=getJenksBreaks(-log10(x$cumulative), 3, subset = NULL)[2]
  point = subset(x, -log10(x$cumulative) <= d)[1, 'combination']
  return(point)}

find.jenks_Splits = function(x, n, k){
  d=getJenksBreaks(-log10(x$cumulative), n, subset = NULL)[k]
  point = subset(x, -log10(x$cumulative) <= d)[1, 'combination']
  return(point)}

contrast_res = readRDS(RESULTS)

RES= list()

for (i in 1:length(contrast_res)) {
  print(names(contrast_res)[i])
  res <- unique(contrast_res[[i]]$gseca[,c("gene_set","AS")]) 
  res <- res[order(res$AS),]
  res$combination=1:nrow(res)
  res$AS2 <- res$AS+0.0000000001
  res$cumulative = cumsum(res$AS2)
  #res = subset(res, AS<=0.05)
  ngs = ifelse((max(res$combination) >= 500), yes = max(res$combination), no = 500)
  print(paste0('ngs: ',ngs))
  relevant_results2 = find.jenks_Splits(res, n=as.integer(ngs/500)+2 , k = as.integer(ngs/500)+1 )
  print(paste0('n relevant GSs: ',relevant_results2))
  p1 = plot(res$combination, -log10(res$cumulative), main = names(contrast_res)[i] )
  abline(v = as.integer(relevant_results2), col='blue')
  
  
  MIN = min(res$AS)
  MAX = max(res$AS)
  
  res <- res[1:as.integer(relevant_results2),]
  
  MAX_jenks = max(res$AS)
  print(paste0('max AS: ',MAX_jenks))
  
  RES[[i]] = list('RES' = res, 'MAX_jenks' = MAX_jenks)
  
}


RES_filter = list()

for (i in 1:length(contrast_res)) {
  print(names(contrast_res)[i])
  res <- unique(contrast_res[[i]]$gseca[,c("gene_set","AS")]) 
  res <- res[order(res$AS),]
  res$combination=1:nrow(res)
  res$AS2 <- res$AS+0.0000000001
  res$cumulative = cumsum(res$AS2)
  res = subset(res, AS<=0.01)
  ngs = ifelse((max(res$combination) >= 500), yes = max(res$combination), no = 500)
  print(paste0('ngs: ',ngs))
  relevant_results2 = find.jenks_Splits(res, n=as.integer(ngs/500)+2 , k = as.integer(ngs/500)+1 )
  print(paste0('n relevant GSs: ',relevant_results2))
  p1 = plot(res$combination, -log10(res$cumulative), main = names(contrast_res)[i] )
  abline(v = as.integer(relevant_results2), col='blue')
  
  
  MIN = min(res$AS)
  MAX = max(res$AS)
  
  res <- res[1:as.integer(relevant_results2),]
  
  MAX_jenks = max(res$AS)
  print(paste0('max AS: ',MAX_jenks))
  
  RES_filter[[i]] = list('RES' = res, 'MAX_jenks' = MAX_jenks)
  
}

NTOP =10
to_plot <- lapply(RES_filter, function(x) head(x$RES[,1:2], n=NTOP))
names(to_plot) = names(contrast_res)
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


# Heatmap ==========
m_cluster = m
m_cluster[is.na(m_cluster)] <- max(m_cluster, na.rm=T)+0.00000001

# expression of pathways
expression = readRDS('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE136447/TPM_proteincoding.rds')
metadata = read.delim('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE136447/metadata.txt')
gs = readRDS('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE136447/go_developmental_process.rds')
metadata_feature = "cell.type.ch1"

genesets = lapply(gs, function(set){set <- bitr(set,  fromType ="ALIAS", toType = c("ENSEMBL"), OrgDb = org.Hs.eg.db)
set = set$ENSEMBL})
cumulative = ldply(genesets, function(x){ r = colSums(expression[which(expression$ensembl_gene_id%in%x), 2:ncol(expression)])})
rownames(cumulative) = cumulative$.id
cumulative$.id <- NULL

#gruppo - rest, >0 maggire gruppo, < 0 maggiore rest
alt_dir <- list()
for(i in unique(metadata[,metadata_feature])) {
  cidx_case <- metadata[which(metadata[,metadata_feature]==i),"Sample"]
  cidx_rest <- metadata[which(metadata[,metadata_feature]!=i),"Sample"]
  alt_dir[[i]] <- apply(cumulative[,cidx_case],1,median) - apply(cumulative[,cidx_rest],1,median)
}
alt_dir <- do.call(cbind.data.frame,alt_dir)

names = toupper(rownames(m_cluster))
names = gsub(' ', '_', names)

alt_dir_plot = alt_dir[rownames(alt_dir)%in%names,]
alt_dir_plot = alt_dir_plot[order(match(rownames(alt_dir_plot), names)),] #order as m_cluster

col_fun = circlize::colorRamp2(c(-1, 1), c("#f18f01", "#0cce6b"))
rownames(m_cluster) <- gsub("^GO\\_","",rownames(m_cluster))
rownames(m_cluster) <- gsub("\\_"," ",rownames(m_cluster))
rownames(m_cluster) <- gsub("(\\w)(\\w*)", "\\U\\1\\L\\2", rownames(m_cluster), perl=TRUE)
h <- Heatmap(m_cluster
        , col = colorRamp2(c(0,1.688e-12, max(m_cluster, na.rm=T)+0.00000001), colors = c('#0d00a4', '#4361ee','white'))
        , cluster_rows = T
        , cluster_column_slices = T
        , cluster_columns = F
        , row_split = 7
        , show_row_dend = F
        , row_title = NULL
        , row_names_gp = gpar(fontsize=6)
        , row_names_side = 'left'
        , column_names_gp = gpar(fontsize=6)
        , width = ncol((m_cluster))*unit(5, "mm")
        , height = nrow((m_cluster))*unit(5, "mm")
        , column_names_rot = 45
        , border = T
        , na_col = "white"
        , name = "AS"
        , cell_fun = function(j, i, x, y, width, height, fill) {
          if( m_cluster[i,j] < max(m_cluster, na.rm=T) ){
            grid.circle(x = x, y = y, r = (abs(alt_dir_plot[i, j])/max(abs(alt_dir_plot)))^(1/4) * min(unit.c(width, height)), #/max(abs(alt_dir_plot))
                        gp = gpar(fill = col_fun(sign(alt_dir_plot[i, j])), col = NA))}
        }

        , column_title = "GO: Developmental Process"
        , column_title_gp = gpar(fontsize=8))

outfile <- '/hpcnfs/data/cgb_epi/scGSECA/Results/GSE136447/protein_coding/contrast_res.go_developmental_process.cell_type_ch1.AS_direction.heatmap.pdf'
pdf(file = outfile, paper = "a4", height = unit(8,'cm'), width = unit(5,'cm'))
draw(h)
dev.off()



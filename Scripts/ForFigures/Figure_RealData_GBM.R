#Figure RealData GBM analysis
setwd('/Volumes/Dexter/REALDATA_analysis/GSE84465/')
#PANEL tsne =========
t = readRDS('TPM_proteincoding.rds')
m = read.delim('metadata.txt')

library(Seurat)
set.seed(51294)
ma = Seurat::CreateSeuratObject(counts = as.matrix(t[,2:ncol(t)]))
ma@assays$RNA@data = log(x = as.matrix(t[,2:ncol(t)]) + 1)

ma <- FindVariableFeatures(ma, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(ma)
ma <- ScaleData(ma, features = all.genes)
ma <- RunPCA(ma, features = VariableFeatures(object = ma))
DimPlot(ma, reduction = "pca")
ElbowPlot(ma)
ma <- RunTSNE(ma, dims = 1:15)
DimPlot(ma, reduction = "tsne")

all(colnames(ma) == m$Sample)
m = m[order(match(m$Sample,colnames(ma) )),]
ma@meta.data = cbind(ma@meta.data,m )

pdf('/Volumes/Dexter/FIGURE_scGSECA/gbm_tsne_seurat.pdf', width = 6, height = 4)
DimPlot(ma, reduction = "tsne", group.by = 'metadata_features')+scale_color_manual(values= c('#00A362', '#001a70'))+ labs(color = 'phenotype')
dev.off()

#EC maps =========

setwd('/Volumes/Dexter/scGSECA/')

source('./Scripts/R/scGSECA_general_config.R')
source('./Scripts/R/jenks.R')
source('./Scripts/R/scGSECA_filterResults_visualizeMultipleComparisons.R')

RESULTS = readRDS('/Volumes/Dexter/REALDATA_analysis/GSE84465/KEGG/contrast_res.cereda_158_KEGG.metadata_features.rds')

reduced = selectAGS(RESULTS, method='Jenks')
plotResults_scGSECAcomparisons(reduced, NTOP = 5)

input = subset(RESULTS$Neoplastic$gseca, gene_set %in% reduced$results$Neoplastic$gene_set)

input$p.emp=NA
input$sr=NA

pdf('/Volumes/Dexter/REALDATA_analysis/GSE84465/KEGG/2023_check_paper/ECmap_gbm_neoVSnormal_top5.pdf', width = 7, height = 4)
GSECA.ECmap(input,  p_adj=0.1, AS=1, pemp = 0.01 , SR=0.7, toprank = 5)
dev.off()


RESULTS = readRDS('/Volumes/Dexter/REALDATA_analysis/GSE84465/KEGG/contrast_res.cereda_158_KEGG.metadata_features.rds')

reduced = selectAGS(RESULTS, method='Jenks')
plotResults_scGSECAcomparisons(reduced, NTOP = NULL)

input = subset(RESULTS$Neoplastic$gseca, gene_set %in% reduced$results$Neoplastic$gene_set)

input$p.emp=NA
input$sr=NA



pdf('/Volumes/Dexter/REALDATA_analysis/GSE84465/KEGG/2023_check_paper/ECmap_gbm_neoVSnormal_ALL.pdf', width = 7, height = 7)
GSECA.ECmap(input,  p_adj=0.1, AS=1, pemp = 0.01 , SR=0.7)
dev.off()




#PANEL GSA+textmining =========
#__collect_results ================
OUTDIR= getwd()

lf = list.files(path = './KEGG', pattern = 'enrich', full.names = T, recursive = T)
lf = lf[grepl('lmFit', lf)]
lf = lf[grepl('_GSE84465', lf)]
lf = lf[!(grepl('cell_type', lf))]

for (i in lf){
  
  name=sapply(strsplit(i, split = '/'), tail, 1)
  name=gsub('_GSE84465.rds', '', name)
  
  NTOP=20
  t=readRDS(i)
  #names(t) =  names(contrast_labels)
  
  to_plot=data.frame(geneset = c('fake_geneset'))
  
  for (comp in 1:length(t)){
    print(comp)
    
    if(nrow(t[[comp]])==0){next}
    rownames(t[[comp]]) = gsub('_UCell','',rownames(t[[comp]]))
    t[[comp]]$gene_set = rownames(t[[comp]])
    to_plot = merge(to_plot, t[[comp]][,c('gene_set', 'adj.P.Val')], by.x = 'geneset', by.y='gene_set', all = T)
    colnames(to_plot)[ncol(to_plot)] = names(t)[comp]}
  
  rownames(to_plot) = to_plot$geneset
  if (length(rownames(to_plot))!=1){
    saveRDS(to_plot, paste0(OUTDIR, '/KEGG/heatmap_', name, '.rds') )
    
    o <- data.matrix(to_plot)
    oo = matrix(o[,2:ncol(o)], nr = nrow(o), dimnames = list(rownames(o), colnames(o)[2:ncol(o)]))
    
    #oo[is.na(oo)] <- 1.5
    
    pdf(paste0(OUTDIR, '/KEGG/heatmap_', name, '.pdf'), width = 13, height = 23)
    print(Heatmap(matrix = oo, 
                  name = name,
                  col=colorRamp2(breaks = seq(0,0.015,length.out=4), colors = rev(RColorBrewer::brewer.pal(9,"Blues")[c(2,4,5,9)])),
                  #col = rev(RColorBrewer::brewer.pal(9,"Blues")[c(2,4,5,9)]),
                  row_names_side = 'left',
                  na_col = "white",
                  cluster_rows = F,
                  cluster_columns = F,
                  row_names_gp = gpar(fontsize=8),
                  column_names_gp = gpar(fontsize=6),
                  width = ncol(as.data.frame(oo))*unit(5, "mm"),
                  height = nrow(as.data.frame(oo))*unit(5, "mm"),
                  border = T
    ))
    dev.off()
    rm(to_plot)}
}



#__collect_results_pvalue ================

lf = list.files(path = './KEGG', pattern = 'enrich', full.names = T, recursive = T)
lf = lf[grepl('lmFit', lf)]
lf = lf[grepl('_GSE84465', lf)]
lf = lf[!(grepl('cell_type', lf))]

top_GSA_list = list()
j=1
for (i in lf){
  
  name=sapply(strsplit(i, split = '/'), tail, 1)
  name=gsub('_GSE84465.rds', '', name)
  
  NTOP=10
  t=readRDS(i)
  #names(t) =  names(contrast_labels)
  
  to_plot=data.frame(geneset = c('fake_geneset'))
  
  for (comp in 1:length(t)){
    print(comp)
    
    if(nrow(t[[comp]])==0){next}
    rownames(t[[comp]]) = gsub('_UCell','',rownames(t[[comp]]))
    t[[comp]]$gene_set = rownames(t[[comp]])
    t[[comp]]= t[[comp]][order(t[[comp]]$P.Value),]
    to_plot = merge(to_plot, t[[comp]][1:NTOP,c('gene_set', 'P.Value')], by.x = 'geneset', by.y='gene_set', all = T)
    colnames(to_plot)[ncol(to_plot)] = name}
  
  top_GSA_list[[j]] = as.data.frame(to_plot) 
  j=j+1}


top_GSA_list  = lapply(top_GSA_list, function(x){x=x[order(x[,2]),]})

#collapse results into a data.frame
pval_df_results = Reduce(function(x, y) merge(x, y, by="geneset", all=T), top_GSA_list)

#add scGSECA results 

RESULTS = './KEGG/contrast_res.cereda_158_KEGG.metadata_features.rds'

NTOP = 10

contrast_res <- readRDS(RESULTS)

to_plot <- lapply(contrast_res, function(x) head(x$res, n=NTOP))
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
    if(length(m_ij)!=0) m[i,j] <- m_ij
  }
}

m=as.data.frame(m)
m$geneset = rownames(m)



pval_df_results = Reduce(function(x, y) merge(x, y, by="geneset",all=T), list(m, pval_df_results))

rownames(pval_df_results) = pval_df_results$geneset
pval_df_results$geneset <- NULL

#pval_df_results[is.na(pval_df_results)] <- 1 


##__collect ALL results for ordering=====
#GSA
lf = list.files(path = './KEGG', pattern = 'enrich', full.names = T, recursive = T)
lf = lf[grepl('lmFit', lf)]
lf = lf[grepl('_GSE84465', lf)]
lf = lf[!(grepl('cell_type', lf))]

GSAtot = list()
j=1
for (i in lf){
  
  name=sapply(strsplit(i, split = '/'), tail, 1)
  name=gsub('_GSE84465.rds', '', name)
  
  t=readRDS(i)
  
  to_plot=data.frame(geneset = c('fake_geneset'))
  
  for (comp in 1:length(t)){
    print(comp)
    
    if(nrow(t[[comp]])==0){next}
    rownames(t[[comp]]) = gsub('_UCell','',rownames(t[[comp]]))
    t[[comp]]$gene_set = rownames(t[[comp]])
    t[[comp]]= t[[comp]][order(t[[comp]]$P.Value),]
    to_plot = merge(to_plot, t[[comp]][,c('gene_set', 'P.Value')], by.x = 'geneset', by.y='gene_set', all = T)
    colnames(to_plot)[ncol(to_plot)] = name}
  
  GSAtot[[j]] = as.data.frame(to_plot) 
  j=j+1}


GSAtot  = lapply(GSAtot, function(x){x=x[order(x[,2]),]})

#scGSECA
RESULTS = './KEGG/contrast_res.cereda_158_KEGG.metadata_features.rds'

contrast_res <- readRDS(RESULTS)

to_plot <- lapply(contrast_res, function(x) head(x$res, n=Inf))
to_plot_m <- melt(to_plot)
nm_rows   <- unique(to_plot_m$gene_set)
nm_cols   <- unique(to_plot_m$L1)
mall <- matrix(data = NA
               , nrow = length(nm_rows)
               , ncol = length(nm_cols)
               , dimnames = list(nm_rows,nm_cols))

for(i in nm_rows) {
  for(j in nm_cols) {
    message(" -- ", i, " - ", j)
    m_ij <- to_plot_m[which(to_plot_m$gene_set==i & to_plot_m$L1==j),"value"]
    if(length(m_ij)!=0) m[i,j] <- m_ij
  }
}

mall=as.data.frame(mall)
mall$geneset = rownames(mall)


#__heatmaps============

ordinamento = pval_df_results

ordinamento$Neoplastic = match(rownames(pval_df_results), rownames(mall))
ordinamento$AUCell_enrichments_lmFit =  match(rownames(pval_df_results), GSAtot[[1]]$geneset)
ordinamento$GSVA_enrichments_lmFit =  match(rownames(pval_df_results), GSAtot[[2]]$geneset)
ordinamento$ssGSEA_enrichments_lmFit =  match(rownames(pval_df_results), GSAtot[[3]]$geneset)
ordinamento$UCell_enrichments_lmFit =  match(rownames(pval_df_results), GSAtot[[4]]$geneset)
colnames(ordinamento) = c('scGSECA', 'AUCell', 'GSVA', 'ssGSEA', 'UCell')

ordinamento = ordinamento[2:nrow(ordinamento), ]

hc = hclust(dist((ordinamento)))
row_order = rownames(ordinamento)[rev(hc$order)]
row_order = rev(row_order)


row_order2 = str_replace(row_order, "PATHWAY", "")
row_order2 = str_replace_all(row_order2, "_", " ")
row_order2 = str_replace_all(row_order2, "KEGG", "")
row_order2 = as.data.frame(row_order2)
row_order2$gstot = row_order

#___add results from textmining: NEOPLASTIC+pathways =====
df =  read.csv(paste0(OUTDIR,'/KEGG/2023_check_paper/text_mining_neoplastic_allpathwaysTop10_gbm_2023-05-10.csv'))

text_mining = df[,c(1,4)]
pub_count = merge(row_order2, text_mining, by.x='row_order2', by.y = 'gs',all = T)
pub_count = pub_count[order(match(pub_count$gstot, row_order)),]
colnames(pub_count)[3] = 'AGS+neoplastic' 
pub_count$`AGS+neoplastic` = cut(pub_count$`AGS+neoplastic`, breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = T)


#___add results from textmining: GBM+NEOPLASTIC+pathways =======
df_gbm_neo =  read.csv(paste0(OUTDIR,'/KEGG/2023_check_paper/text_mining_neoplastic_gbm_allpathwaysTop10_gbm_2023-05-10.csv'))

text_mining2 = df_gbm_neo[,c(1,4)]
pub_count2 = merge(row_order2, text_mining2, by.x='row_order2', by.y = 'gs',all = T)
pub_count2 = pub_count2[order(match(pub_count2$gstot, row_order)),]
colnames(pub_count2)[3] = 'AGS+neoplastic+gbm' 
pub_count2$`AGS+neoplastic+gbm` = cut(pub_count2$`AGS+neoplastic+gbm`, breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = T)

#___add results from textmining: GBM+pathways =======
df_gbm= read.csv(paste0(OUTDIR,'/KEGG/2023_check_paper/text_mining_gbm_allpathwaysTop10_gbm_2023-05-10.csv'))

text_mining3 = df_gbm[,c(1,4)]
pub_count3 = merge(row_order2, text_mining3, by.x='row_order2', by.y = 'gs',all = T)
pub_count3 = pub_count3[order(match(pub_count3$gstot, row_order)),]
colnames(pub_count3)[3] = 'AGS+gbm' 
pub_count3$`AGS+gbm` = cut(pub_count3$`AGS+gbm`, breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = T)


#___add results from textmining: BRAIN+NEOPLASTIC+pathways =======
df_brainNeo= read.csv(paste0(OUTDIR,'/KEGG/2023_check_paper/text_mining_neoplastic_brain_allpathwaysTop10_gbm_2023-05-10.csv'))

text_mining4 = df_brainNeo[,c(1,4)]
pub_count4 = merge(row_order2, text_mining4, by.x='row_order2', by.y = 'gs',all = T)
pub_count4 = pub_count4[order(match(pub_count4$gstot, row_order)),]
colnames(pub_count4)[3] = 'AGS+brain+neoplastic' 
pub_count4$`AGS+brain+neoplastic` = cut(pub_count4$`AGS+brain+neoplastic`, breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = T)

pub_count = merge(pub_count, pub_count2[,c(1,3)], by.x='row_order2', by.y='row_order2')
pub_count = merge(pub_count, pub_count3[,c(1,3)], by.x='row_order2', by.y='row_order2')
pub_count = merge(pub_count, pub_count4[,c(1,3)], by.x='row_order2', by.y='row_order2')

pub_count = pub_count[order(match(pub_count$gstot, row_order)), ]

pub_count$`AGS+neoplastic` <- addNA(pub_count$`AGS+neoplastic`)
pub_count$`AGS+neoplastic+gbm` <- addNA(pub_count$`AGS+neoplastic+gbm`)
pub_count$`AGS+gbm` <- addNA(pub_count$`AGS+gbm`)
pub_count$`AGS+brain+neoplastic` <- addNA(pub_count$`AGS+brain+neoplastic`)

levels(pub_count$`AGS+neoplastic`) <- c('[1,5]', '(5,15]', '(15,50]', '(50,200]', '(200,1.4e+03]', '0')
levels(pub_count$`AGS+neoplastic+gbm`) <- c('[1,5]', '(5,15]', '(15,50]', '(50,200]', '(200,1.4e+03]', '0')
levels(pub_count$`AGS+gbm`) <- c('[1,5]', '(5,15]', '(15,50]', '(50,200]', '(200,1.4e+03]', '0')
levels(pub_count$`AGS+brain+neoplastic`) <- c('[1,5]', '(5,15]', '(15,50]', '(50,200]', '(200,1.4e+03]', '0')


anno_text = columnAnnotation(TM_NEO = pub_count$`AGS+neoplastic`, 
                             TM_GBM_NEO = pub_count$`AGS+neoplastic+gbm`,
                             TM_GBM = pub_count$`AGS+gbm`,
                             TM_BRAIN_NEO =pub_count$`AGS+brain+neoplastic`,    
                             col=list(TM_NEO=c(`0` ="white", `[1,5]`="white", `(5,15]`='#BFE6EE',`(15,50]`='#64a4ce',`(50,200]`="#1965a0", `(200,1.4e+03]`='#000c33'),
                                      TM_GBM_NEO=c(`0` ="white",`[1,5]`="white", `(5,15]`='#BFE6EE',`(15,50]`='#64a4ce',`(50,200]`="#1965a0", `(200,1.4e+03]`='#000c33'),
                                      TM_GBM=c(`0` ="white",`[1,5]`="white", `(5,15]`='#BFE6EE',`(15,50]`='#64a4ce',`(50,200]`="#1965a0", `(200,1.4e+03]`='#000c33'),
                                      TM_BRAIN_NEO=c(`0` ="white",`[1,5]`="white", `(5,15]`='#BFE6EE',`(15,50]`='#64a4ce',`(50,200]`="#1965a0", `(200,1.4e+03]`='#000c33')),
                             show_legend = c(TRUE, FALSE, FALSE, FALSE))




colfun = circlize::colorRamp2(c(0, 10, 20, 50, max(ordinamento, na.rm = T)), c("#d00000", '#e69919','#b5e48c',"#d7e3fc", "white"))

ordinamento = ordinamento[order(match(rownames(ordinamento), row_order)), ]

matrice = t(ordinamento)

pdf('KEGG/2023_check_paper/GBM_scGSECA_GSA_textmining.pdf', height = 14, width = 20 )
Heatmap(matrix = matrice, 
        name = 'GBM', 
        col = colfun,
        #clustering_distance_rows = "pearson",
        #clustering_distance_columns = "pearson",
        row_names_side = 'left',
        na_col = "white",
        #row_order = row_order,
        cluster_rows = F,
        cluster_columns = F,
        column_names_side = 'top',
        row_names_gp = gpar(fontsize=8),
        column_names_gp = gpar(fontsize=6),
        cell_fun = function(j, i, x, y, width, height, fill){grid.text(sprintf("%s",matrice[i, j]), x, y, gp = gpar(col=ifelse(matrice[i, j]<=10, yes = 'black', no = '#707576'),fontsize = 7) )},
        width = ncol(as.data.frame(matrice))*unit(5, "mm"),
        height = nrow(as.data.frame(matrice))*unit(5, "mm"), 
        bottom_annotation = anno_text,
        heatmap_legend_param = list(col_fun = colfun, title = "Prop", at = c(0, 10, 20, 50, max(matrice, na.rm = T))),
        border = T)

dev.off()






















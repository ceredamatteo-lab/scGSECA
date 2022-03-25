#alternatives methods to scGSECA 

#prove su dati simulati 
setwd('~/Desktop/GSE93593/beta0.25_gamma0.25_p100_fc2_n600/')

#tpm = readRDS('TPM_proteincoding_160322.rds')



#AUCell ======================
#BiocManager::install("AUCell")

library(AUCell)
library(NMF)
library(caret)

#exprMatrix = readRDS('fc_counts/counts_alterations_fc100_170322.rds')
#exprMatrix = readRDS('TPM_proteincoding_160322.rds')
#exprMatrix = readRDS('TPM_proteincoding.rds')
exprMatrix = readRDS('~/Desktop/GSE93593/GSE93593/TPM_proteincoding.rds')

exprMatrix <- as.matrix(exprMatrix[,2:ncol(exprMatrix)])


cells_rankings <- AUCell_buildRankings(exprMatrix)

#geneSets <- readRDS('fc_counts/pl.rds')
#geneSets <- readRDS('pl.rds')
geneSets <- readRDS('~/Desktop/Info_datasets/pl_msigdb_C8.rds')

cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)

#pdf('AUCell_tpm_160322.pdf', paper = 'a4')
#pdf('AUCell_counts_alterations_fc100.pdf', paper = 'a4')
par(mfrow=c(3,3))
set.seed(123)
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=F, nCores=1, assign=TRUE)
#dev.off()

warningMsg <- sapply(cells_assignment, function(x) x$aucThr$comment)
warningMsg[which(warningMsg!="")]

cellsAssigned <- lapply(cells_assignment, function(x) x$assignment)
assignmentTable <- reshape2::melt(cellsAssigned, value.name="cell")
colnames(assignmentTable)[2] <- "geneSet"
head(assignmentTable)

assignmentMat <- table(assignmentTable[,"geneSet"], assignmentTable[,"cell"])
assignmentMat = data.frame(unclass(assignmentMat))


set.seed(123)
pdf('miniAssigMat_tpm_160322.pdf', paper = "a4")
aheatmap(assignmentMat, scale="none", color="black", legend=FALSE)
dev.off()


table((names(cellsAssigned)%in%assignmentTable$geneSet))

add_non_discriminative_gs = data.frame(matrix(0, ncol = 600, nrow = 39))
colnames(add_non_discriminative_gs)  = colnames(assignmentMat)
rownames(add_non_discriminative_gs) = names(cellsAssigned)[!names(cellsAssigned)%in%assignmentTable$geneSet]

assignmentMat = rbind.data.frame(assignmentMat, add_non_discriminative_gs)



true = factor(ifelse(grepl('FC', colnames(assignmentMat)), yes = '1', '0'), levels=c('0','1'))
#auc = factor(assignmentMat[1,], levels=c('0','1'))

F1= apply(assignmentMat, 1, function(c){ c = factor(c, levels=c('0','1'))
  accuracy = confusionMatrix(c, true, mode = "everything", positive="1")$overall['Accuracy']
  return(accuracy)})

F1 = as.data.frame(F1)
F1$geneset = ifelse(grepl('DEGS', rownames(F1)), yes = 'DEG', no='GS')
ggplot(F1, aes(x=geneset, y=F1))+geom_boxplot()



#UCell ======================
#remotes::install_github("carmonalab/UCell", ref="v1.3", force = T)

library(UCell)
library(reshape2)
library(ggplot2)
library(dplyr)
set.seed(123)

# ggplot(as.data.frame(AUC.wilcox.results))+geom_boxplot(aes(x=factor(ifelse(grepl('DEGS', Signature), yes = 'DEG', 'nonDEG'), levels=c('DEG','nonDEG')), y=-log10(Wilcox)))+
#   theme_bw()+ylab('-log10 Wilcox_p.val')+xlab('')
# 
# 
# p <- ggplot(melted, aes(x = Signature, y = UCell_score, color = cell_type)) + geom_boxplot( outlier.size = 0) + theme_minimal() +
#   theme(axis.text.x = element_blank())+facet_grid(~geneset)+scale_color_manual(values = c('#7400b8', '#5390d9'))
# 
# p1 <- ggplot(subset(melted, geneset =='DEG'), aes(x = Signature, y = UCell_score, color = cell_type)) + geom_boxplot( outlier.size = 0) + theme_minimal() +
#   theme(axis.text.x = element_blank())+scale_color_manual(values = c('#7400b8', '#5390d9'))+ylim(0,0.2)
# p2 <- ggplot(subset(melted, geneset =='nonDEG'), aes(x = Signature, y = UCell_score, color = cell_type)) + geom_boxplot( outlier.size = 0) + theme_minimal() +
#   theme(axis.text.x = element_blank())+scale_color_manual(values = c('#7400b8', '#5390d9'))+ylim(0,0.2)
# grid.arrange(p1,p2, ncol=2)

f = list.dirs(path ='~/Desktop/GSE93593',full.names = T, recursive = F) 
f <- f[ grepl('beta', f) ]

OUTDIR = '~/Desktop/GSE93593/UCell_results_simulations/'

for (i in 1:length(f)){
  
  exp.mat = readRDS(paste0(f[i],'/TPM_proteincoding.rds'))
  signatures =  readRDS(paste0(f[i],'/pl.rds'))
  m = exp.mat[,2:ncol(exp.mat)]
  
  sim_name = unlist(strsplit(f[i], '/'))[6]
  
  u.scores <- ScoreSignatures_UCell(m, features = signatures)
  
  melted <- reshape2::melt(u.scores)
  colnames(melted) <- c("Cell", "Signature", "UCell_score")
  melted$cell_type = factor(ifelse(grepl('FC', melted$Cell), yes = 'altered', 'normal'), levels=c('altered','normal'))
  melted$geneset = factor(ifelse(grepl('DEGS', melted$Signature), yes = 'DEG', 'nonDEG'), levels=c('DEG','nonDEG'))
  
  AUC.wilcox.results = melted %>% 
    group_by(Signature) %>% 
    do(w = wilcox.test(UCell_score~cell_type, data=., paired=FALSE)) %>% 
    dplyr::summarise(Signature, Wilcox = w$p.value)
  
  UCell = subset(AUC.wilcox.results, Wilcox<=0.01)
  saveRDS(UCell, paste0(OUTDIR,'/enrichments_', sim_name,'.rds'))
}



#AddModuleScore Seurat =================
library(tidyverse)
library(RColorBrewer)
library(Seurat)

pbmc <- CreateSeuratObject(counts = exp.mat[, 2:ncol(exp.mat) ], min.cells = 1, min.features = 1) %>% 
  SetIdent(value = "seurat_annotations") %>%
  SCTransform(verbose = FALSE) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims=1:30, verbose = FALSE)

# Basic UMAP plot with Seurat's cell type annotations
DimPlot(pbmc, label = TRUE, repel = TRUE) + NoLegend()



#PAGODA2 =========
library(pagoda2)

exp.mat = readRDS('TPM_proteincoding.rds')
signatures =  readRDS('pl.rds')

m = exp.mat[,2:ncol(exp.mat)]

labels = factor(ifelse(grepl('FC', colnames(m)), yes = '1', '0'), levels=c('0','1'))
names(labels)=colnames(m)

# p2 <- Pagoda2$new(as.matrix(m), modelType="raw")
# 
# p2$getHierarchicalDiffExpressionAspects(groups = labels)
# 
# 
# 
# p2$calculatePcaReduction(type = 'raw', nPcs=50,use.odgenes=F,fastpath=F)
# 
# 
# 
# 
# env = unlist(unique(signatures))  
# 
# p2$testPathwayOverdispersion(go.env , verbose=TRUE, correlation.distance.threshold=0.95, recalculate.pca=T)




go.env <- list2env(signatures)
r <- Pagoda2$new(as.matrix(m),modelType = 'raw') #raw matrix not used in the following analysis
r$reductions$normalized <- t(m)[rownames(r$counts), colnames(r$counts)]   #processed data used in the next steps
r$calculatePcaReduction(type='normalized', nPcs=50, use.odgenes=F, maxit=1000, name='sPCA')
cinesinoresult = r$testPathwayOverdispersion(go.env,type = 'normalized' , verbose=TRUE, correlation.distance.threshold=0.95, plot = T, top.aspects = 100,)
r$getHierarchicalDiffExpressionAspects(type='normalized', groups = labels)


r$misc$pathwayODInfo
str(r$misc$pathwayOD)



# https://bioconductor.org/packages/devel/bioc/vignettes/GSVA/inst/doc/GSVA.html#6_Example_applications tutorial
#GSVA ===================================================
library(GSVA)
library(limma)

f = list.dirs(path ='~/Desktop/GSE93593',full.names = T, recursive = F) 
f <- f[ grepl('beta', f) ]

metadata = read.delim('~/Desktop/GSE93593/metadata.txt')
mod <- model.matrix(~ 1 + metadata$metadata_features)

OUTDIR = '~/Desktop/GSE93593/GSVA_results_simulations/'

for (i in 1:length(f)){
  
  exp.mat = readRDS(paste0(f[i],'/TPM_proteincoding.rds'))
  signatures =  readRDS(paste0(f[i],'/pl.rds'))
  m = exp.mat[,2:ncol(exp.mat)]
  
  sim_name = unlist(strsplit(f[i], '/'))[6]
  
  gsva.es <- gsva(as.matrix(m), signatures, verbose=FALSE, parallel.sz=2)
  saveRDS(gsva.es, paste0(OUTDIR,'/GSVA_', sim_name,'.rds'))
  
  fit <- lmFit(gsva.es, mod)
  fit <- eBayes(fit)
  tt <- topTable(fit, adjust.method = 'BH', p.value = 0.01)
  saveRDS(tt, paste0(OUTDIR,'/enrichments_', sim_name,'.rds'))
}


#ssGSEA =================================================
library(GSVA)
library(limma)

f = list.dirs(path ='~/Desktop/GSE93593',full.names = T, recursive = F) 
f <- f[ grepl('beta', f) ]

metadata = read.delim('~/Desktop/GSE93593/metadata.txt')
mod <- model.matrix(~ 1 + metadata$metadata_features)

OUTDIR = '~/Desktop/GSE93593/ssGSEA_results_simulations/'

for (i in 1:length(f)){
  
  exp.mat = readRDS(paste0(f[i],'/TPM_proteincoding.rds'))
  signatures =  readRDS(paste0(f[i],'/pl.rds'))
  m = exp.mat[,2:ncol(exp.mat)]
  
  sim_name = unlist(strsplit(f[i], '/'))[6]
  
  ssgsea.es <- gsva(as.matrix(m), signatures, method = 'ssgsea', verbose=FALSE, parallel.sz=2)
  saveRDS(ssgsea.es, paste0(OUTDIR,'/ssGSEA_', sim_name,'.rds'))
  
  fit <- lmFit(ssgsea.es, mod)
  fit <- eBayes(fit)
  tt <- topTable(fit, adjust.method = 'BH', p.value = 0.01)
  saveRDS(tt, paste0(OUTDIR,'/enrichments_', sim_name,'.rds'))
}





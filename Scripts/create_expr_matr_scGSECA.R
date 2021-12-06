#Dataset signed with + are loaded as expression matrices on the repository scGSECA


#Load packages

library(ggplot2)
library(stringr)
library(R.utils)
library(data.table)
library(scRNAseq)
library(dplyr)
library(plyr)
library(xlsx)
library(gdata)

setwd('~/Downloads/')



source('/Volumes/Dexter/Pipelines/Utils/utils_RNA.R')
fromCountsToTPMs  <- function(COUNTS, gene_encoding){
  
  map = readRDS('/Volumes/Dexter/REFERENCES/reference_hg19_GRCh37_proteincoding_lengths.rds')
  
  if(gene_encoding == 'ENSEMBL'){
    intersection = intersect(rownames(COUNTS), map$gene_id_ensg)
    COUNTS = subset(COUNTS, rownames(COUNTS)%in%  intersection )
    
    
    map = map[which(map$gene_id_ensg%in%intersection),]
    map = map[match(rownames(COUNTS), map$gene_id_ensg),]
    
    
    tpm <- countToTpm2(counts = COUNTS , effLen = map[,'width']) 
    tpm = cbind.data.frame(map$gene_id_ensg, tpm) ######
    
  } else if(gene_encoding == 'GENE_NAME'){
    intersection = intersect(rownames(COUNTS), map$gene_name)
    COUNTS = subset(COUNTS, rownames(COUNTS)%in%  intersection )
    
    
    map = map[which(map$gene_name%in%intersection),]
    map = map[match(rownames(COUNTS), map$gene_name),]
    
    tpm <- countToTpm2(counts = COUNTS , effLen = map[,'width']) 
    
    tpm = cbind.data.frame(map$gene_id_ensg, tpm) #######
  } 
  else {
    
    print('No valid gene-encoding')
    break()}
  
  return(tpm)}





#+GSE93593 - Differentiation 125d ===================================

diff=read.csv('GSE93593_counts.csv')
anno_diff = read.delim('GSE93593_metadata.tsv', sep='\t')
rownames(diff)=diff$X
eg_GSE93593 = colSums(diff>0)

tpm_diff <- fromCountsToTPMs(diff[,2:1734], 'GENE_NAME')



colnames(tpm_diff)[1] = 'ensembl_gene_id'
saveRDS(tpm_diff, '/Volumes/Dexter/temporaneo/Datasets/GSE93593_tpm_proteincoding.rds')
# tpm_diff = readRDS('/Volumes/Dexter/temporaneo/Datasets/GSE93593_tpm_proteincoding.rds')
# 
# eg = colSums(tpm_diff>1)
# 
# 
# 
# tpm_diff[tpm_diff<1] <- 0 
# #data = data[which(rowSums(data[,2:ncol(data)]>0)>10), ]
# 
# eg_tpm = colSums(tpm_diff>0)
# set.seed(51294)
# 
# m = tpm_diff[, sample(1:ncol(tpm_diff), size = 30, replace = F)]
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# ggplot(m, aes(x=(value)))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM)')+ylab('Density')+xlim(-7,16)



#+GSE81547 - pancreas aging =====================

f  <- list.files(path='~/Downloads/GSE81547_RAW/',
                 recursive=F,
                 pattern="GSM",
                 full.names=T)

matrix=fread(f[[1]])
matrix=as.data.frame(matrix)
matrix$V2<- NULL

for (i in f[1:length(f)]){
  
  cell=fread(i)  
  df_name = str_match(i, "GSE81547_RAW//\\s*(.*?)\\s*.csv")[,2]
  if( all(cell$V1==matrix$V1)==T) {
    matrix = cbind.data.frame(matrix, cell$V2)
    colnames(matrix)[ncol(matrix)] <- df_name
  } else {print('AZZ, é sbagliato!' )}
  
} 

rownames(matrix) <- matrix$V1
matrix$V1 <- NULL

tpm <- fromCountsToTPMs(matrix, 'GENE_NAME')

colnames(tpm)[1] = 'ensembl_gene_id'
saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/GSE81547_tpm_proteincoding.rds')

#tpm = readRDS('/Volumes/Dexter/temporaneo/Datasets/GSE81547_tpm_proteincoding.rds')



eg_GSE81547 = colSums(tpm>1)



#+E-MTAB-6819 - embryo ============================


data = MessmerESCData()

low.qual <- ifelse(data$`post-analysis well quality`=='pass' , TRUE, FALSE)
#batch1and2 <- ifelse(data$`experiment batch`=='3' , FALSE, TRUE)

selected_data = data[, low.qual]

expr = selected_data@assays@data$counts

tpm <- fromCountsToTPMs(expr, 'ENSEMBL')

colnames(tpm)[1] = 'ensembl_gene_id'
saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/E-MTAB-6819_QCpass_tpm_proteincoding.rds')

#tpm = readRDS( '/Volumes/Dexter/temporaneo/Datasets/E-MTAB-6819_QCpass_tpm_proteincoding.rds')




eg_E_MTAB_6819 = colSums(tpm>1)

# m = tpm[,2:31]
# m[m<1] <-0
# m=as.data.frame(m)
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# pdf('/Volumes/Dexter/GBM/Results_paper/Figures/side/E-MTAB-6819_QCpass_profiles.pdf', width = 7, height = 3)
# ggplot(m, aes(x=(value), color=variable ))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')
# dev.off()
# 
# 
# 
# low_qual_data = data[, !(low.qual)]
# 
# expr_lQC = low_qual_data@assays@data$counts
# 
# tpm_lQC <- fromCountsToTPMs(expr_lQC, 'ENSEMBL')
# eg_lQC = colSums(tpm_lQC>1)
# 
# m = tpm_lQC[,2:31]
# m[m<1] <-0
# m=as.data.frame(m)
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# pdf('/Volumes/Dexter/GBM/Results_paper/Figures/side/E-MTAB-6819_QCfail_profiles.pdf', width = 7, height = 3)
# ggplot(m, aes(x=(value), color=variable ))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')
# dev.off()

#+GSE136447 - embryo ===============================

data = read.delim('GSE136447_555sample_gene_count_matrix.txt')

data$ensembl_gene = sapply(strsplit(data$gene_id, "\\."), "[[", 1)
data = ddply(data[,2:557], "ensembl_gene", numcolwise(sum))

rownames(data) <- data$ensembl_gene


tpm <- fromCountsToTPMs(data[,2:ncol(data)], 'ENSEMBL')


colnames(tpm)[1] = 'ensembl_gene_id'
saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/GSE136447_tpm_proteincoding.rds')
#tpm = readRDS('/Volumes/Dexter/temporaneo/Datasets/GSE136447_tpm_proteincoding.rds')

eg_GSE136447 = colSums(tpm>1)

# m = tpm[,2:31]
# m[m<=1] <-0
# m=as.data.frame(m)
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# ggplot(m, aes(x=(value), color=variable ))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')

#+GSE104276 - brain prefrontal ============================

expr = read.table('GSE104276_all_pfc_2394_UMI_count_NOERCC.xls')

anno = read.xlsx('GSE104276_readme_sample_barcode.xlsx', sheetIndex = 5, rowNames=TRUE) #sheetName = "SampleInfo"

tpm <- fromCountsToTPMs(expr, 'GENE_NAME')
colnames(tpm)[1] = 'ensembl_gene_id'

saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/GSE104276_tpm_proteincoding.rds')
eg_GSE104276 = colSums(tpm>1)





#+GSE132044 - Systematic comparative analysis of single cell RNA-sequencing methods ===========


comp = Matrix::readMM('GSE132044_pbmc_hg38_count_matrix.mtx')
comp = as.data.frame(as.matrix(comp))


comp_rows = read.delim('GSE132044_pbmc_hg38_gene.tsv', header = F)
row_description = do.call(rbind, str_split(comp_rows$V1, '\\_', n = 2)) 
colnames(row_description) = c('ensembl', 'gene_name')

comp_cols = read.delim('GSE132044_pbmc_hg38_cell.tsv', header = F)


samples_description = do.call(rbind, strsplit(comp_cols$V1, '\\.')) 
colnames(samples_description) = c('cell_type', 'protocol', 'cell_id')
samples_description = as.data.frame(samples_description)
colnames(comp) = paste0(samples_description$cell_type, '_', samples_description$cell_id)

comp = comp[, which(samples_description$protocol == 'Smart-seq2') ] #select only ells sequenced with smart-seq2 protocol
comp = cbind(row_description, comp)
rownames(comp) = comp$ensembl

tpm <- fromCountsToTPMs(comp[,3:ncol(comp)], 'ENSEMBL')
colnames(tpm)[1] = 'ensembl_gene_id'

eg_GSE132044 = colSums(tpm>1)

saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/GSE132044_smarts2_tpm_proteincoding.rds')
#saveRDS(comp, '/Volumes/Dexter/Datasets/GSE132044/GSE132044_pbmc_hg38_cell.rds')
# saveRDS(samples_description, '/Volumes/Dexter/Datasets/GSE132044/GSE132044_pbmc_hg38_cell_annotation.rds')
# 
# comp_anno = read.delim('scRNAseqSystemicComparison 2021-11-26 14.03.tsv', header = T)
# saveRDS(comp_anno, '/Volumes/Dexter/Datasets/GSE132044/GSE132044_scRNAseqSystemicComparison.rds')
# 
# 
# rm(comp, comp_rows, comp_anno, comp_cols, samples_description)

#+E-MTAB-5061 - pancreas ============================


data = SegerstolpePancreasData(ensembl = T)

low.qual <- ifelse(data$`single cell well quality`=='OK' , TRUE, FALSE)

selected_data = data[, low.qual]

expr = selected_data@assays@data$counts
rownames(expr) = data@rowRanges@ranges@NAMES


tpm <- fromCountsToTPMs(expr, 'ENSEMBL')

colnames(tpm)[1] = 'ensembl_gene_id'
saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/E-MTAB-5061_QCpass_tpm_proteincoding.rds')

eg_E_MTAB_5061 = colSums(tpm>1)

#tpm = readRDS( '/Volumes/Dexter/temporaneo/Datasets/E-MTAB-5061_QCpass_tpm_proteincoding.rds')

#+E-MTAB-6678 - Decidua ========================

d=read.delim('raw_data_ss2.txt')
rownames(d) = sapply(strsplit(d$Gene, "\\_"), tail, 1)


tpm <- fromCountsToTPMs(d[,2:ncol(d)], 'ENSEMBL')
colnames(tpm)[1] = 'ensembl_gene_id'

saveRDS(tpm, '/Volumes/Dexter/temporaneo/Datasets/E-MTAB-6678_tpm_proteincoding.rds')

eg_E_MTAB_6678 = colSums(tpm>1)

d_anno = read.delim('meta_ss2.txt')




#GSE75659 - Dissecting the clonal nature of allelic expression in somatic cells by single-cell RNA-seq ============
f  <- list.files(path='~/Downloads/GSE75659_RAW/',
                 recursive=F,
                 pattern="Tcell",
                 full.names=T)

matrix=fread(f[[1]])
matrix=as.data.frame(matrix[, c("#Gene_symbol", 'Refseq_IDs')])

for (i in f[1:length(f)]){
  
  cell=fread(i)  
  df_name = str_match(i, "GSE75659_RAW//\\s*(.*?)\\s*_expression")[,2]
  if( all(cell$ensG==matrix$ensG)==T) {
    matrix = cbind.data.frame(matrix, cell$count)
    colnames(matrix)[ncol(matrix)] <- df_name
  } else {print('AZZ, é sbagliato!' )}
  
} 

#GSE89232 - dendritic cells/cord blood/blood ========================
a = read.delim("GSE89232_expMatrix.txt")
a_anno = read.delim('GSE89232_metadata.tsv')








#GSE73727 dataset - Human Pancreatic Islets ===========================



f  <- list.files(path='~/Downloads/GSE73727_RAW/',
                 recursive=F,
                 pattern="counts",
                 full.names=T)


matrix=fread(f[[1]])
matrix=as.data.frame(matrix)
colnames(matrix)[5] = str_match(f[[1]], "GSE73727_RAW//\\s*(.*?)\\s*_sample_")[,2]

for (i in f[2:length(f)]){
  
  cell=fread(i)  
  df_name = str_match(i, "GSE73727_RAW//\\s*(.*?)\\s*_sample_")[,2]
  if( all(cell$ensG==matrix$ensG)==T) {
    matrix = cbind.data.frame(matrix, cell$count)
    colnames(matrix)[ncol(matrix)] <- df_name
  } else {print('AZZ, é sbagliato!' )}
  
} 





#GSE76381 - midbrain ===========================

#embryo midbrain 
data = LaMannoBrainData(which ='human-embryo' ,ensembl = T)
d = data@assays@data$counts
colnames(d) = data$Cell_ID


cpm_d = apply(d, 2, function(c) {c=(c/sum(c))*1000000})

m = cpm_d[,1:30]
m[m<=1] <-0
m=as.data.frame(m)

m = melt(m)
m$value = log2(m$value)
m=subset(m, is.finite(value))


ggplot(m, aes(x=(value), color=variable ))+
  geom_density(aes(group=variable), alpha=0.5)+
  geom_density(aes(x=value))+
  theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')


eg = colSums(cpm_d>1)

#embryo stem cells
data1 = LaMannoBrainData(which ='human-es' ,ensembl = T)
d1 = data1@assays@data$counts
colnames(d1) = data1$Cell_ID

cpm_d1 = apply(d1, 2, function(c) {c=(c/sum(c))*1000000})
m = cpm_d1[,2:31]
m[m<=1] <-0
m=as.data.frame(m)

m = melt(m)
m$value = log2(m$value)
m=subset(m, is.finite(value))


ggplot(m, aes(x=(value), color=variable ))+
  geom_density(aes(group=variable), alpha=0.5)+
  geom_density(aes(x=value))+
  theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')

eg1 = colSums(cpm_d1>0)


#embryo ips
data3 = LaMannoBrainData(which ='human-ips' ,ensembl = T) 
d3 = data3@assays@data$counts
colnames(d3) = data3$Cell_ID

cpm_d3 <- apply(d3, 2, function(c) {c=(c/sum(c))*1000000})

m = cpm_d3[,2:31]
m[m<=1] <-0
m=as.data.frame(m)

m = melt(m)
m$value = log2(m$value)
m=subset(m, is.finite(value))


ggplot(m, aes(x=(value), color=variable ))+
  geom_density(aes(group=variable), alpha=0.5)+
  geom_density(aes(x=value))+
  theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')

eg3 = colSums(cpm_d3>1)

























rownames(matrix) = matrix$ensG

tpm = fromCountsToTPMs(matrix[,5:ncol(matrix)], 'ENSEMBL')


a= matrix[,1:4]
f= a[duplicated(a$ensG),]

#intestine microbio
library(Seurat)
SS2 = readRDS('SS2_CD4_JAMES_filtered_AB.rds')
SS = read.csv2('GSE83139_tbx-v-f-norm-ntv-cpms.csv', sep = '\t')

oo <- read.csv('~/Downloads/GSE83139_tbx-v-f-norm-ntv-cpms.csv', sep='\t', header = T)

SS2@assays$RNA[1:10,1:10]

SS2_anno = read.delim('HumanEndocrinePancreas 2021-11-26 10.47.tsv')









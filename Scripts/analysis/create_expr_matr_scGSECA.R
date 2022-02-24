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
library(data.table)

#In file 'scGSECA/Datasets/datasets.txt' it is stored a download link for each dataset.
#Running by command line 'wget provided.link', raw data used in this script are downloaded in the current directory. 
#When download link is not provided, dataset can be imported using scRNAseq R package. 

source('Scripts/R/scGSECA_general_config.R')

setwd('~/Downloads/')


path_map_hg19 = 'annotation/reference_hg19_GRCh37_proteincoding_lengths.rds'
path_map_GRCh38 = 'annotation/gencode_hsapiens_32.basic.annotation.full.gene_length.rds'


#+GSE84465 - glioblastoma ===================================

#matrix = read.csv('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/GSE84465_GBM_All_data.csv', header = T, sep = '')
#write.csv(matrix, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/gbm_raw_counts.csv' )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE84465/raw_counts.csv', header = T, sep = '')

tpm = fromCountsToTPMs(matrix, path_map_hg19, gene_encoding = 'GENE_NAME')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/gbm_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/gbm_TPM_proteincoding.rds')



#+SRA275902 - tonsil ===================================
# tonsil = readRDS('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/GSE70580_RAW/GSE70580_expr_matrix.rds')
# rownames(tonsil) = tonsil$V1
# tonsil$V1 = NULL
#
#write.csv(tonsil, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/tonsil_raw_counts.csv' )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/SRA275902/raw_counts.csv', header = T, sep = '')

tpm = fromCountsToTPMs(matrix, path_map_hg19, gene_encoding = 'GENE_NAME')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/tonsil_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/tonsil_TPM_proteincoding.rds')


#+E-MTAB-3929 - embryo1 ===================================
devel = read.table('/Volumes/Dexter/Datasets/Smart-seq/E-MTAB-3929/counts.txt')

#write.csv(devel, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo1_raw_counts.csv' )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/E-MTAB-3929/raw_counts.csv')

tpm = fromCountsToTPMs(matrix, path_map_hg19, gene_encoding = 'GENE_NAME')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo1_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/embryo1_TPM_proteincoding.rds')


#+GSE99795 - LNCaP ===================================
# prostate = readRDS('/Volumes/Dexter/Datasets/Smart-seq/E-GEOD-99795_prostate/prostate_raw_counts.rds')
#
#write.csv(prostate, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/LNCaP_raw_counts.csv' )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE99795/raw_counts.csv')

tpm = fromCountsToTPMs(matrix, path_map_hg19, gene_encoding = 'ENSEMBL')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/LNCaP_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/LNCaP_TPM_proteincoding.rds')



#+GSE93593 - embryo4 ===================================

# diff=read.csv('GSE93593_counts.csv')
# rownames(diff)=diff$X
# diff$X <- NULL

#write.csv(diff, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo4_raw_counts.csv' )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE93593/raw_counts.csv')

tpm <- fromCountsToTPMs(matrix, path_map_hg19, 'GENE_NAME')

colnames(tpm)[1] = 'ensembl_gene_id'
#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo4_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/embryo4_TPM_proteincoding.rds')



#+GSE81547 - pancreas2 =====================

# f  <- list.files(path='~/Downloads/GSE81547_RAW/',
#                  recursive=F,
#                  pattern="GSM",
#                  full.names=T)
# 
# matrix=fread(f[[1]])
# matrix=as.data.frame(matrix)
# matrix$V2<- NULL
# 
# for (i in f[1:length(f)]){
# 
#   cell=fread(i)
#   df_name = str_match(i, "GSE81547_RAW//\\s*(.*?)\\s*.csv")[,2]
#   if( all(cell$V1==matrix$V1)==T) {
#     matrix = cbind.data.frame(matrix, cell$V2)
#     colnames(matrix)[ncol(matrix)] <- df_name
#   } else {print('sbagliato!' )}
# 
# }

#rownames(matrix) <- matrix$V1
#matrix$V1 <- NULL

#write.csv(matrix, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/pancreas2_raw_counts.csv')

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE81547/raw_counts.csv')

tpm <- fromCountsToTPMs(matrix, path_map_hg19, 'GENE_NAME')

colnames(tpm)[1] = 'ensembl_gene_id'
#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/pancreas2_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/pancreas2_TPM_proteincoding.rds')


#+E-MTAB-6819 - embryo3 ============================


# data = MessmerESCData()
# 
# low.qual <- ifelse(data$`post-analysis well quality`=='pass' , TRUE, FALSE)
# 
# selected_data = data[, low.qual]
# 
# expr = selected_data@assays@data$counts

#write.csv(expr, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo3_QCpass_raw_counts.csv' )
#write.table(selected_data@colData, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo3_QCpass_metadata.txt', sep="\t",row.names=FALSE )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/E-MTAB-6819/raw_counts.csv')
meta = read.table('/hpcnfs/data/cgb_epi/scGSECA/Datasets/E-MTAB-6819/metadata.txt', sep="\t")

tpm <- fromCountsToTPMs(matrix, path_map_GRCh38, 'ENSEMBL')

colnames(tpm)[1] = 'ensembl_gene_id'
#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo3_QCpass_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/embryo3_QCpass_TPM_proteincoding.rds')


#+GSE136447 - embryo2 ===============================

# data = read.delim('GSE136447_555sample_gene_count_matrix.txt')
# 
# data$ensembl_gene = sapply(strsplit(data$gene_id, "\\."), "[[", 1)
# data = ddply(data[,2:557], "ensembl_gene", numcolwise(sum))
# 
# rownames(data) <- data$ensembl_gene
# data$ensembl_gene<-NULL

data = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE136447/raw_counts.csv')

tpm <- fromCountsToTPMs(data, path_map_GRCh38, 'ENSEMBL')

colnames(tpm)[1] = 'ensembl_gene_id'
#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo2_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/embryo2_TPM_proteincoding.rds')


#+GSE104276 - brain ============================

#expr = read.table('GSE104276_all_pfc_2394_UMI_count_NOERCC.xls')

#anno = read.xlsx('GSE104276_readme_sample_barcode.xlsx', sheetIndex = 5, rowNames=TRUE) #sheetName = "SampleInfo"


#write.csv(expr, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/brain_raw_counts.csv' )
#write.table(selected_data@colData, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/brain_metadata.txt', sep="\t",row.names=FALSE )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE104276/raw_counts.csv')
meta = read.table('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE104276/metadata.txt', sep="\t")


tpm <- fromCountsToTPMs(matrix, path_map_hg19, 'GENE_NAME')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/brain_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/brain_TPM_proteincoding.rds')


#+GSE132044 - PBMC ===========

# comp = Matrix::readMM('GSE132044_pbmc_hg38_count_matrix.mtx')
# comp = as.data.frame(as.matrix(comp))
# 
# 
# comp_rows = read.delim('GSE132044_pbmc_hg38_gene.tsv', header = F)
# row_description = do.call(rbind, str_split(comp_rows$V1, '\\_', n = 2)) 
# colnames(row_description) = c('ensembl', 'gene_name')
# 
# comp_cols = read.delim('GSE132044_pbmc_hg38_cell.tsv', header = F)
# 
# 
# samples_description = do.call(rbind, strsplit(comp_cols$V1, '\\.')) 
# colnames(samples_description) = c('cell_type', 'protocol', 'cell_id')
# samples_description = as.data.frame(samples_description)
# colnames(comp) = paste0(samples_description$cell_type, '_', samples_description$cell_id)
# 
# comp = comp[, which(samples_description$protocol == 'Smart-seq2') ] #select only ells sequenced with smart-seq2 protocol
# comp = cbind(row_description, comp)
# rownames(comp) = comp$ensembl

#write.csv(comp[,3:ncol(comp)], '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/PBMC_smarts2_raw_counts.csv' )
matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE132044/raw_counts.csv')


tpm <- fromCountsToTPMs(matrix, path_map_GRCh38, 'ENSEMBL')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/PBMC_smarts2_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/PBMC_smarts2_TPM_proteincoding.rds')


#saveRDS(comp, '/Volumes/Dexter/Datasets/GSE132044/GSE132044_pbmc_hg38_cell.rds')
# saveRDS(samples_description, '/Volumes/Dexter/Datasets/GSE132044/GSE132044_pbmc_hg38_cell_annotation.rds')
# 
# comp_anno = read.delim('scRNAseqSystemicComparison 2021-11-26 14.03.tsv', header = T)
# saveRDS(comp_anno, '/Volumes/Dexter/Datasets/GSE132044/GSE132044_scRNAseqSystemicComparison.rds')
# 
# 
# rm(comp, comp_rows, comp_anno, comp_cols, samples_description)

#+E-MTAB-5061 - pancreas1 ============================

# 
# data = SegerstolpePancreasData(ensembl = T)
# 
# low.qual <- ifelse(data$`single cell well quality`=='OK' , TRUE, FALSE)
# 
# selected_data = data[, low.qual]
# 
# expr = selected_data@assays@data$counts
# rownames(expr) = data@rowRanges@ranges@NAMES


#write.csv(expr, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/pancreas1_QCpass_raw_counts.csv' )
#write.table(selected_data@colData, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/pancreas1_QCpass_metadata.txt', sep="\t",row.names=FALSE )

matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/E-MTAB-5061/raw_counts.csv')
meta = read.table('/hpcnfs/data/cgb_epi/scGSECA/Datasets/E-MTAB-5061/metadata.txt', sep="\t")

tpm <- fromCountsToTPMs(matrix, path_map_hg19, 'ENSEMBL')

colnames(tpm)[1] = 'ensembl_gene_id'
#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/pancreas1_QCpass_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/pancreas1_QCpass_TPM_proteincoding.rds')


#+E-MTAB-6678 - embryo5 ========================

# d=read.delim('raw_data_ss2.txt')
# rownames(d) = sapply(strsplit(d$Gene, "\\_"), tail, 1)

#write.csv(d[,2:ncol(d)], '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo5_raw_counts.csv' )
matrix = read.csv('/hpcnfs/data/cgb_epi/scGSECA/Datasets/E-MTAB-6678/raw_counts.csv')

tpm <- fromCountsToTPMs(matrix, path_map_GRCh38, 'ENSEMBL')
colnames(tpm)[1] = 'ensembl_gene_id'

#saveRDS(tpm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/embryo5_TPM_proteincoding.rds')
saveRDS(tpm, '/scratchnet/cgb_epi/Data/embryo5_TPM_proteincoding.rds')














# #GSE75659 - Dissecting the clonal nature of allelic expression in somatic cells by single-cell RNA-seq ============
# f  <- list.files(path='~/Downloads/GSE75659_RAW/',
#                  recursive=F,
#                  pattern="Tcell",
#                  full.names=T)
# 
# matrix=fread(f[[1]])
# matrix=as.data.frame(matrix[, c("#Gene_symbol", 'Refseq_IDs')])
# 
# for (i in f[1:length(f)]){
#   
#   cell=fread(i)  
#   df_name = str_match(i, "GSE75659_RAW//\\s*(.*?)\\s*_expression")[,2]
#   if( all(cell$ensG==matrix$ensG)==T) {
#     matrix = cbind.data.frame(matrix, cell$count)
#     colnames(matrix)[ncol(matrix)] <- df_name
#   } else {print('AZZ, é sbagliato!' )}
#   
# } 
# 
# #GSE89232 - dendritic cells/cord blood/blood ========================
# a = read.delim("GSE89232_expMatrix.txt")
# a_anno = read.delim('GSE89232_metadata.tsv')
# 
# 
# 
# 
# 
# 
# 
# 
# #GSE73727 dataset - Human Pancreatic Islets ===========================
# 
# 
# 
# f  <- list.files(path='~/Downloads/GSE73727_RAW/',
#                  recursive=F,
#                  pattern="counts",
#                  full.names=T)
# 
# 
# matrix=fread(f[[1]])
# matrix=as.data.frame(matrix)
# colnames(matrix)[5] = str_match(f[[1]], "GSE73727_RAW//\\s*(.*?)\\s*_sample_")[,2]
# 
# for (i in f[2:length(f)]){
#   
#   cell=fread(i)  
#   df_name = str_match(i, "GSE73727_RAW//\\s*(.*?)\\s*_sample_")[,2]
#   if( all(cell$ensG==matrix$ensG)==T) {
#     matrix = cbind.data.frame(matrix, cell$count)
#     colnames(matrix)[ncol(matrix)] <- df_name
#   } else {print('AZZ, é sbagliato!' )}
#   
# } 
# 
# 
# 
# 
# 
# #GSE76381 - midbrain ===========================
# 
# #embryo midbrain 
# data = LaMannoBrainData(which ='human-embryo' ,ensembl = T)
# d = data@assays@data$counts
# colnames(d) = data$Cell_ID
# 
# 
# cpm_d = apply(d, 2, function(c) {c=(c/sum(c))*1000000})
# 
# m = cpm_d[,1:30]
# m[m<=1] <-0
# m=as.data.frame(m)
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# 
# ggplot(m, aes(x=(value), color=variable ))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')
# 
# 
# eg = colSums(cpm_d>1)
# 
# #embryo stem cells
# data1 = LaMannoBrainData(which ='human-es' ,ensembl = T)
# d1 = data1@assays@data$counts
# colnames(d1) = data1$Cell_ID
# 
# cpm_d1 = apply(d1, 2, function(c) {c=(c/sum(c))*1000000})
# m = cpm_d1[,2:31]
# m[m<=1] <-0
# m=as.data.frame(m)
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# 
# ggplot(m, aes(x=(value), color=variable ))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')
# 
# eg1 = colSums(cpm_d1>0)
# 
# 
# #embryo ips
# data3 = LaMannoBrainData(which ='human-ips' ,ensembl = T) 
# d3 = data3@assays@data$counts
# colnames(d3) = data3$Cell_ID
# 
# cpm_d3 <- apply(d3, 2, function(c) {c=(c/sum(c))*1000000})
# 
# m = cpm_d3[,2:31]
# m[m<=1] <-0
# m=as.data.frame(m)
# 
# m = melt(m)
# m$value = log2(m$value)
# m=subset(m, is.finite(value))
# 
# 
# ggplot(m, aes(x=(value), color=variable ))+
#   geom_density(aes(group=variable), alpha=0.5)+
#   geom_density(aes(x=value))+
#   theme_minimal()+xlab('log(TPM>1)')+ylab('Density')+xlim(-3,16)+theme(legend.position = 'none')
# 
# eg3 = colSums(cpm_d3>1)










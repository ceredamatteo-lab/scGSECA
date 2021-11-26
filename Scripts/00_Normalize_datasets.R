#calculate simple TPM for datasets

#source('/Volumes/Dexter/Pipelines/Utils/utils_RNA.R')

countToTpm2 = function(counts, effLen){
  tpms <- apply(counts, 2,
                function(x,y) {
                  rate <- log(x) - log(y)
                  denom <- log(sum(exp(rate), na.rm = T))
                  c <- exp(rate - denom + log(1e6))
                  return(c)
                }, y=effLen
  )
  return(tpms)
}



fromCountsToTPMs  <- function(COUNTS, gene_encoding){
  
  map = readRDS('/Volumes/Dexter/REFERENCES/reference_hg19_GRCh37_proteincoding_lengths.rds')
  
  if(gene_encoding == 'ENSEMBL'){
    intersection = intersect(rownames(COUNTS), map$gene_id_ensg)
    COUNTS = subset(COUNTS, rownames(COUNTS)%in%  intersection )
    
    
    map = map[which(map$gene_id_ensg%in%intersection),]
    map = map[match(rownames(COUNTS), map$gene_id_ensg),]
    
    
    tpm <- countToTpm2(counts = COUNTS , effLen = map[,'width']) 
    tpm = cbind.data.frame(map$gene_id_ensg, COUNTS) ######
    
  } else if(gene_encoding == 'GENE_NAME'){
    intersection = intersect(rownames(COUNTS), map$gene_name)
    COUNTS = subset(COUNTS, rownames(COUNTS)%in%  intersection )
    
    
    map = map[which(map$gene_name%in%intersection),]
    map = map[match(rownames(COUNTS), map$gene_name),]
    
    tpm <- countToTpm2(counts = COUNTS , effLen = map[,'width']) 
    
    tpm = cbind.data.frame(map$gene_id_ensg, COUNTS) #######
  } 
  else {
    
    print('No valid gene-encoding')
    break()}
  
  return(tpm)}


darmanis = read.csv('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/GSE84465_GBM_All_data.csv', header = T, sep = '')
tpm_gbm = fromCountsToTPMs(darmanis, gene_encoding = 'GENE_NAME')
colnames(tpm_gbm)[1] = 'ensembl_gene_id'
#summary(apply(tpm_gbm[,2:ncol(tpm_gbm)], 2, function(c) min(c[c>0]))) 
saveRDS(tpm_gbm, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/gbm_TPM_proteincoding.rds')




# tonsil_panglao = readRDS('~/Desktop/PHD/SC_projects/scGSECA/Results/tonsil/tonsil_counts.rds')
# tonsil_reconstructed = readRDS('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/GSE70580_RAW/GSE70580_expr_matrix.rds')
# common_genes=intersect(tonsil_reconstructed$V1, rownames(tonsil_panglao))
# tonsil = subset(tonsil_reconstructed, V1%in%common_genes)
# 
# rownames(tonsil) = tonsil$V1
# tonsil$V1 <- NULL
# saveRDS(tonsil, '/Volumes/Dexter/Datasets/Smart-seq/Tonsil/counts_tonsil_paper.rds')
# tonsil = readRDS('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/counts_tonsil_paper.rds')


tonsil = readRDS('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/GSE70580_RAW/GSE70580_expr_matrix.rds')
rownames(tonsil) = tonsil$V1
tonsil$V1 = NULL
tpm_tonsil = fromCountsToTPMs(tonsil, gene_encoding = 'GENE_NAME')
colnames(tpm_tonsil)[1] = 'ensembl_gene_id'
#summary(apply(tpm_tonsil[,2:ncol(tpm_tonsil)], 2, function(c) min(c[c>0])))
saveRDS(tpm_tonsil, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/tonsil_TPM_proteincoding.rds')




devel = read.table('/Volumes/Dexter/Datasets/Smart-seq/E-MTAB-3929/counts.txt')
tpm_devel = fromCountsToTPMs(devel, gene_encoding = 'GENE_NAME')
colnames(tpm_devel)[1] = 'ensembl_gene_id'
#summary(apply(tpm_devel[,2:ncol(tpm_devel)], 2, function(c) min(c[c>0])))
saveRDS(tpm_devel, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/development_TPM_proteincoding.rds')




prostate = readRDS('/Volumes/Dexter/Datasets/Smart-seq/E-GEOD-99795_prostate/prostate_raw_counts.rds')
tpm_prostate = fromCountsToTPMs(prostate, gene_encoding = 'ENSEMBL')
colnames(tpm_prostate)[1] = 'ensembl_gene_id'
#summary(apply(tpm_devel[,2:ncol(tpm_devel)], 2, function(c) min(c[c>0])))
saveRDS(tpm_prostate, '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/prostate_TPM_proteincoding.rds')




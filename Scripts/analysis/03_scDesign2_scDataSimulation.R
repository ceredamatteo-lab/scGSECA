library(scDesign2)
library(copula)    # corKendall
library(Rtsne)
library(plyr)      # mapvalues
library(reshape2)  # melt
library(gridExtra) # arrangeGrob
library(ggpubr)    # as_ggplot
library(cowplot)   # draw_plot_label
library(ggplot2)
library(Seurat)
library(factoextra)
library(ggsignif)

#source('/Volumes/Dexter/Pipelines/Utils/utils_RNA.R')
source('~/Pipelines/Utils/utils_RNA.R')

fromCountsToTPMs  <- function(COUNTS, gene_encoding){
  
  map = readRDS('/scratchnet/cgb/SC/reference_hg19_GRCh37_proteincoding_lengths.rds')
  #map = readRDS('/Volumes/Dexter/REFERENCES/reference_hg19_GRCh37_proteincoding_lengths.rds')
  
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


#GBM ======================================
#darmanis = read.csv('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/GSE84465_GBM_All_data.csv', header = T, sep = '')
darmanis = read.csv('/scratchnet/cgb/SC/Data/GSE84465_GBM_All_data.csv', header = T, sep = '')
gbm = darmanis
colnames(gbm) <- rep('cellula', ncol(gbm))

unique_cell_type <- names(table(colnames(gbm)))


RNGkind() #"Mersenne-Twister" "Inversion"        "Rejection" 
RNGkind("L'Ecuyer-CMRG")

n_cell_new = 4000

# fit model and simulate data 
set.seed(1)
copula_result <- fit_model_scDesign2(as.matrix(gbm),
                                     "cellula", 
                                     sim_method = 'copula',
                                     ncores = 2)
sim_count_copula <- simulate_count_scDesign2(copula_result,
                                             n_cell_new, 
                                             sim_method = 'copula')

# save the model parameters and the simulated data 
saveRDS(copula_result, file = '~/Desktop/PHD/SC_projects/SC_simulations/Results/scDesign2_copula_result_monotype_gbm_4000simulatedCells.rds')
saveRDS(sim_count_copula, file = '~/Desktop/PHD/SC_projects/SC_simulations/Results/scDesign2_counts_monotype_gbm_4000simulatedCells.rds')


#sim_count_copula = readRDS('~/Desktop/PHD/SC_projects/SC_simulations/Results/scDesign2_counts_monotype_gbm_4000simulatedCells.rds')
sim_count_copula = readRDS('/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_gbm_4000simulatedCells.rds')


rownames(sim_count_copula)=rownames(gbm)

tpm_sim_count_copula = fromCountsToTPMs(sim_count_copula, gene_encoding = 'GENE_NAME')
#saveRDS(tpm_sim_count_copula, '~/Desktop/PHD/SC_projects/SC_simulations/Results/scDesign2_tpm_pc_monotype_gbm_4000simulatedCells.rds')
saveRDS(tpm_sim_count_copula, '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_tpm_pc_monotype_gbm_4000simulatedCells.rds')


#DEVELOPMENT ===============================
#devel = read.table('/Volumes/Dexter/Datasets/Smart-seq/E-MTAB-3929/counts.txt')
devel = read.table('/scratchnet/cgb/SC/Data/simple_counts/counts.txt')

colnames(devel) <- rep('cellula', ncol(devel))
unique_cell_type <- names(table(colnames(devel)))

n_cell_new = 3000

set.seed(1)
copula_result <- fit_model_scDesign2(as.matrix(devel),
                                     "cellula", 
                                     sim_method = 'copula',
                                     ncores = 10)


sim_count_copula <- simulate_count_scDesign2(copula_result,
                                             n_cell_new, 
                                             sim_method = 'copula')


# save the model parameters and the simulated data 
saveRDS(copula_result, file = '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_copula_result_monotype_development_3000simulatedCells.rds')
saveRDS(sim_count_copula, file = '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_development_3000simulatedCells.rds')

sim_count_copula = readRDS('/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_development_3000simulatedCells.rds')


rownames(sim_count_copula)=rownames(devel)

tpm_sim_count_copula = fromCountsToTPMs(sim_count_copula, gene_encoding = 'GENE_NAME')
saveRDS(tpm_sim_count_copula, '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_tpm_pc_monotype_development_3000simulatedCells.rds')


#PROSTATE ===============================
#prostate = readRDS('/Volumes/Dexter/Datasets/Smart-seq/E-GEOD-99795_prostate/prostate_raw_counts.rds')
prostate = readRDS('/scratchnet/cgb/SC/Data/simple_counts/prostate_raw_counts.rds')

colnames(prostate) <- rep('cellula', ncol(prostate))
unique_cell_type <- names(table(colnames(prostate)))

n_cell_new = 3000

set.seed(1)
copula_result <- fit_model_scDesign2(as.matrix(prostate),
                                     "cellula", 
                                     sim_method = 'copula',
                                     ncores = 10)


sim_count_copula <- simulate_count_scDesign2(copula_result,
                                             n_cell_new, 
                                             sim_method = 'copula')


# save the model parameters and the simulated data
saveRDS(copula_result, file = '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_copula_result_monotype_prostate_3000simulatedCells.rds')
saveRDS(sim_count_copula, file = '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_prostate_3000simulatedCells.rds')


sim_count_copula = readRDS('/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_prostate_3000simulatedCells.rds')


rownames(sim_count_copula)=rownames(prostate)

tpm_sim_count_copula = fromCountsToTPMs(sim_count_copula, gene_encoding = 'ENSEMBL')
saveRDS(tpm_sim_count_copula, '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_tpm_pc_monotype_prostate_3000simulatedCells.rds')



#TONSIL ===============================
#tonsil = readRDS('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/counts_tonsil_paper.rds')
tonsil = readRDS('/scratchnet/cgb/SC/Data/simple_counts/counts_tonsil_paper.rds')

colnames(tonsil) <- rep('cellula', ncol(tonsil))
unique_cell_type <- names(table(colnames(tonsil)))

n_cell_new = 3000

set.seed(1)
copula_result <- fit_model_scDesign2(as.matrix(tonsil),
                                     "cellula", 
                                     sim_method = 'copula',
                                     ncores = 10)


sim_count_copula <- simulate_count_scDesign2(copula_result,
                                             n_cell_new, 
                                             sim_method = 'copula')


# save the model parameters and the simulated data
saveRDS(copula_result, file = '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_copula_result_monotype_tonsil_3000simulatedCells.rds')
saveRDS(sim_count_copula, file = '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_tonsil_3000simulatedCells.rds')


sim_count_copula = readRDS('/scratchnet/cgb/SC/Data/simple_counts/scDesign2_counts_monotype_tonsil_3000simulatedCells.rds')


rownames(sim_count_copula)=rownames(tonsil)

tpm_sim_count_copula = fromCountsToTPMs(sim_count_copula, gene_encoding = 'GENE_NAME')
saveRDS(tpm_sim_count_copula, '/scratchnet/cgb/SC/Data/simple_counts/scDesign2_tpm_pc_monotype_tonsil_3000simulatedCells.rds')



#__PCA ===============================


M=readRDS('~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/gbm_TPM_proteincoding.rds')

a = cbind.data.frame(M[,2:501], tpm_gbm_copula[,2:ncol(tpm_gbm_copula)])

res.pca = prcomp(as.data.frame(t(a))) 

eig.val <- get_eigenvalue(res.pca)
eig.val$variance.percent

#[1] 3.698224e+01 2.304862e+01 4.472852e+00 3.244634e+00 2.928446e+00 2.076719e+00 1.843832e+00 1.713873e+00 1.519950e+00 1.370227e+00 1.157596e+00 1.106193e+00 1.052526e+00
#[14] 9.249080e-01 8.014832e-01 7.412777e-01 6.998565e-01 6.460544e-01 6.006276e-01 4.946271e-01 4.924662e-01 4.045061e-01 3.859743e-01 3.521520e-01 3.282466e-01 3.226342e-01
res.var <- get_pca_var(res.pca)
res.ind <- get_pca_ind(res.pca)

pca=res.ind$coord
pca=as.data.frame(pca)
pca$sample=rownames(pca)
pca$experiment= c(rep('real', 500), rep('scDesign2', 100))



ggplot(pca, aes(x=Dim.1, y=Dim.2))+geom_point(aes(color=experiment))+
  #ggrepel::geom_label_repel(label=pca$sample)+
  theme_bw()+
  xlab('DIM.1 ~37%')+ylab('DIM.2 ~232%')+labs(title = 'PCA gbm')

expressed_genes = apply(a, 2, function(c) sum(c==0))
ggplot()+geom_boxplot(aes(y=expressed_genes, x=pca$experiment))+geom_signif(aes(y=expressed_genes, x=pca$experiment), comparisons =list(c('real', 'scDesign2')))





#all in one ========================
darmanis = read.csv('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/GSE84465_GBM_All_data.csv', header = T, sep = '')
devel = read.table('/Volumes/Dexter/Datasets/Smart-seq/E-MTAB-3929/counts.txt')
prostate = readRDS('/Volumes/Dexter/Datasets/Smart-seq/E-GEOD-99795_prostate/prostate_raw_counts.rds')
tonsil = readRDS('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/counts_tonsil_paper.rds')



library(clusterProfiler)
library(org.Hs.eg.db)
f=bitr(rownames(prostate),'ENSEMBL', "SYMBOL", OrgDb = org.Hs.eg.db, drop = TRUE)
common=intersect(rownames(prostate), f$ENSEMBL)

map = readRDS('/Volumes/Dexter/REFERENCES/reference_hg19_GRCh37_proteincoding_lengths.rds')

prostate = prostate[which(rownames(prostate)%in%common), ]
f = subset(f, ENSEMBL%in%common)
f = f%>%group_by(ENSEMBL)%>%dplyr::slice(1)
f=f[order(match(f$ENSEMBL, rownames(prostate))),]

rownames(prostate)= f$SYMBOL


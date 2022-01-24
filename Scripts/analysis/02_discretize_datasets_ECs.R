#calibrate expression classes 

setwd('/Volumes/Dexter/GBM/Results_paper/')
#setwd("/scratchnet/cgb/SC/Results_discretization") PERALTA
library(plyr)
library(dplyr)
library(ggplot2)
library(matrixStats)
library(gridExtra)
library(stringr)
library(uwot)
library(mclust)


#**GENERATE DATA ===============================================================

# Required: M expression matrix (first column gene names), suggestions for fit by preprocessing step, L cell startification
# be aware to check if cells are in the same order !!!!

#GBM ===========================================================================================================

M = readRDS(file = '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/gbm_TPM_proteincoding.rds')
#M = readRDS('/scratchnet/cgb/SC/Data/gbm_TPM_proteincoding.rds') PERALTA


suggestions = readRDS('02_Preprocessing/ParameterSuggestions_boot10_gbm_TPM_proteincoding.rds')
#suggestions = readRDS('/scratchnet/cgb/SC/GBM_ultima_prova/gbm_TPM_proteincoding/ParameterSuggestions_boot10_gbm_TPM_proteincoding.rds') PERALTA
suggestions = suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]


annotazione = readRDS('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/annotations_gbm_TPM_proteincoding.rds')
#annotazione = readRDS('/scratchnet/cgb/SC/GBM_ultima_prova/annotations_gbm_TPM_proteincoding.rds') PERALTA

#use annotation neoplastic - non neoplastic, CASE = Neoplastic and CNTR = other cell types
L = rep('CNTR', ncol(M)-1)
L[annotazione$cell_type == 'Neoplastic'] = 'CASE'


unimodals = which(suggestions$mfs_model == 1) 
bimodals = which(suggestions$mfs_model == 2)

#_gbm_UNIMODALS ======================
M_uni = M[,c(1, (unimodals+1))]
#saveRDS(M_uni, '02_Preprocessing/M_uni_gbm.rds')
 
L_uni = L[unimodals]
#saveRDS(L_uni, '02_Preprocessing/L_uni_gbm.rds')


source('../Scripts_discretization/02_config_discretize_gaussians.R') #PERALTA

expr_uni = get_expression_dataset(M = M_uni , L = L_uni, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') #PERALTA
geneset <- prepare_pl(pl, expr_uni, annot = NULL)

for (i in 2:8){ 
  #for(i in 9:10){
  df_name = 'gbm'
  
  expr  = get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_uni', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_uni', i, 'EC_', df_name, '.rds') )
  }
  

  


#_gbm_BIMODALS ========================
M_bi = M[,c(1, (bimodals+1))]
#saveRDS(M_bi, '02_Preprocessing/M_bi_gbm.rds')

sugg_bi = suggestions[bimodals,]
sugg_bi = split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
#saveRDS(sugg_bi, '02_Preprocessing/sugg_bi_gbm.rds')

L_bi = L[bimodals]
#saveRDS(L_bi, '02_Preprocessing/L_bi_gbm.rds')

source('../Scripts_paper/02_config_discretize_bimodals.R')
#source('../Scripts_discretization/02_config_discretize_bimodals.R')  PERALTA

expr_bi = get_expression_dataset(M = M_bi , L = L_bi, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file("~/Documents/BACKUP_2021/sarcomi/Data/cereda.158.KEGG.gmt")
#pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') PERALTA
geneset <- prepare_pl(pl, expr_bi, annot = NULL)

for (i in 2:8){ 
  
  df_name = 'gbm'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_bim', i, 'EC_', df_name, '.rds'))

  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})

  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)

  rownames(discretized_matrix) <- discretized_matrix[,1]

  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  

}


for (i in 2:8){ 
#  for (i in 9:10){   
  df_name = 'gbm_post8'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i, posterior.cutoff=0.8)
  saveRDS(expr, paste0('posterior8/expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('posterior8/discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
}




#PROSTATE ===========================================================================================================

M = readRDS('/scratchnet/cgb/SC/Data/prostate_TPM_proteincoding.rds') #PERALTA

suggestions = readRDS('/scratchnet/cgb/SC/PROSTATE_ultima_prova/prostate_TPM_proteincoding/ParameterSuggestions_boot10_prostate_TPM_proteincoding.rds') #PERALTA
suggestions = suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]


annotazione = readRDS('/scratchnet/cgb/SC/PROSTATE_ultima_prova/prostate_annotazioni.rds')


#use annotation untreated - androgen trated CASE = LNCaP_12 hour androgen-treated cell and CNTR = other cell types
L = rep('CNTR', ncol(M)-1)
L[annotazione$`Comment..Sample_source_name.` == 'LNCaP_12 hour androgen-treated cell'] = 'CASE'


unimodals = which(suggestions$mfs_model == 1) 
bimodals = which(suggestions$mfs_model == 2)

#_prostate_UNIMODALS ======================
M_uni = M[,c(1, (unimodals+1))]
sugg_uni = suggestions[unimodals,]
sugg_uni = split(as.data.frame(sugg_uni), seq(nrow(sugg_uni)))
L_uni = L[unimodals]

source('../Scripts_discretization/02_config_discretize_gaussians.R') #PERALTA

expr_uni = get_expression_dataset(M = M_uni , L = L_uni, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') #PERALTA
geneset <- prepare_pl(pl, expr_bi, annot = NULL)

for (i in 2:8){ 
 #for (i in 9:10){ 
  df_name = 'prostate'
  
  expr  = get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_uni', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_uni', i, 'EC_', df_name, '.rds') )

  
}


#_prostate_BIMODALS ========================
M_bi = M[,c(1, (bimodals+1))]
sugg_bi = suggestions[bimodals,]
sugg_bi = split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
L_bi = L[bimodals]

source('../Scripts_paper/02_config_discretize_bimodals.R')
#source('../Scripts_discretization/02_config_discretize_bimodals.R')  PERALTA

expr_bi = get_expression_dataset(M = M_bi , L = L_bi, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file("~/Documents/BACKUP_2021/sarcomi/Data/cereda.158.KEGG.gmt")
#pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') PERALTA
geneset <- prepare_pl(pl, expr_bi, annot = NULL)

for (i in 2:8){ 
  
  df_name = 'prostate'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
  
}


for (i in 2:8){ 
  #for (i in 9:10){ 
  df_name = 'prostate_post8'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i, posterior.cutoff=0.8)
  saveRDS(expr, paste0('posterior8/expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('posterior8/discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
}





#DEVELOPMENT ===========================================================================================================

M = readRDS('/scratchnet/cgb/SC/Data/development_TPM_proteincoding.rds') #PERALTA
suggestions = readRDS('/scratchnet/cgb/SC/DEVEL_ultima_prova/development_TPM_proteincoding/ParameterSuggestions_boot10_development_TPM_proteincoding.rds') #PERALTA
suggestions = suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]

#annotazione = read.delim('~/Desktop/E-MTAB-3929.sdrf.txt', header = T, quote = "")
annotazione = readRDS('/scratchnet/cgb/SC/DEVEL_ultima_prova/annotations_development_TPM_proteincoding.rds') #PERALTA

#use annotation E3,4,5 - E6,7, CASE = E6,7 and CNTR = E3,4,5
L = rep('CNTR', ncol(M)-1)
L[which(annotazione$`Characteristics.developmental.stage.` == 'embryonic day 6' | annotazione$`Characteristics.developmental.stage.` == 'embryonic day 7')] = 'CASE'


unimodals = which(suggestions$mfs_model == 1) 
bimodals = which(suggestions$mfs_model == 2)

#_development_UNIMODALS ======================
M_uni = M[,c(1, (unimodals+1))]
#sugg_uni = suggestions[unimodals,]
#sugg_uni = split(as.data.frame(sugg_uni), seq(nrow(sugg_uni)))
L_uni = L[unimodals]

source('../Scripts_discretization/02_config_discretize_gaussians.R') #PERALTA

expr_uni = get_expression_dataset(M = M_uni , L = L_uni, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') #PERALTA
geneset <- prepare_pl(pl, expr_uni, annot = NULL)

for (i in 2:8){ 
  #for (i in 9:10){ 
  df_name = 'development'
  
  expr  = get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_uni', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_uni', i, 'EC_', df_name, '.rds') )
  
  
}


#_development_BIMODALS ========================
M_bi = M[,c(1, (bimodals+1))]
sugg_bi = suggestions[bimodals,]
sugg_bi = split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
L_bi = L[bimodals]


source('../Scripts_discretization/02_config_discretize_bimodals.R')  #PERALTA

expr_bi = get_expression_dataset(M = M_bi , L = L_bi, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') #PERALTA
geneset <- prepare_pl(pl, expr_bi, annot = NULL)

for (i in 2:8){ 
  
  df_name = 'development'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
  
}

for (i in 2:8){ 
  #for (i in 9:10){   
  df_name = 'development_post8'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i, posterior.cutoff=0.8)
  saveRDS(expr, paste0('posterior8/expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('posterior8/discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
}


#TONSIL ===========================================================================================================

M = readRDS('/scratchnet/cgb/SC/Data/tonsil_TPM_proteincoding.rds') #PERALTA
suggestions = readRDS('/scratchnet/cgb/SC/TONSIL_ultima_prova/tonsil_TPM_proteincoding/ParameterSuggestions_boot10_tonsil_TPM_proteincoding.rds') #PERALTA
suggestions = suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]

#annotazione = read.table('/Volumes/Dexter/Datasets/Smart-seq/Tonsil/TonsilSraRunTable.txt', header = T, sep = ',')

annotazione = readRDS('/scratchnet/cgb/SC/TONSIL_ultima_prova/annotations_tonsil_TPM_proteincoding.rds') #PERALTA
annotazione = annotazione[order(match(annotazione$Sample.Name, colnames(M)[2:ncol(M)] )),]

#use annotation facs_gating  CASE = NK and CNTR = other cell types
L = rep('CNTR', ncol(M)-1)
L[annotazione$facs_gating == 'NK'] = 'CASE'


unimodals = which(suggestions$mfs_model == 1) 
bimodals = which(suggestions$mfs_model == 2)




#_tonsil_UNIMODALS ======================
M_uni = M[,c(1, (unimodals+1))]
#sugg_uni = suggestions[unimodals,]
#sugg_uni = split(as.data.frame(sugg_uni), seq(nrow(sugg_uni)))
L_uni = L[unimodals]

source('../Scripts_discretization/02_config_discretize_gaussians.R') #PERALTA

expr_uni = get_expression_dataset(M = M_uni , L = L_uni, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') #PERALTA
geneset <- prepare_pl(pl, expr_uni, annot = NULL)

for (i in 2:8){ 
  #for (i in 9:10){ 
  df_name = 'tonsil'
  
  expr  = get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_uni', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_uni', i, 'EC_', df_name, '.rds') )
  
}

#_tonsil_BIMODALS ========================
M_bi = M[,c(1, (bimodals+1))]
sugg_bi = suggestions[bimodals,]
sugg_bi = split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
L_bi = L[bimodals]

source('../Scripts_paper/02_config_discretize_bimodals.R')
#source('../Scripts_discretization/02_config_discretize_bimodals.R')  PERALTA

expr_bi = get_expression_dataset(M = M_bi , L = L_bi, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file("~/Documents/BACKUP_2021/sarcomi/Data/cereda.158.KEGG.gmt")
#pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') PERALTA
geneset <- prepare_pl(pl, expr_bi, annot = NULL)

for (i in 2:8){ 
  
  df_name = 'tonsil'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i)
  saveRDS(expr, paste0('expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )

}

for (i in 2:8){ 
  #for (i in 9:10){
  df_name = 'tonsil_post8'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i, posterior.cutoff=0.8)
  saveRDS(expr, paste0('posterior8/expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('posterior8/discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
}


#**PLOT DATA =========================================



#GBM =====================
f <-  list.files(path='Discretizations/GBM/',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
distances_gbm = list()
indx=1
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  distances_gbm = c(distances_gbm, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_gbm_bim_posterior9.pdf')
pdf.options(width =10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[1]])

dev.off()




f <-  list.files(path='Discretizations/GBM',
                 recursive=F,
                 pattern="discretized_exprMatr_bim", 
                 full.names=T)
plots=list()
ARIS = list()
annotation = readRDS('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/annotations_gbm_TPM_proteincoding.rds')

for (g in f){
  
  name <- str_match(g, "Discretizations/GBM/\\s*(.*?)\\s*.rds")[,2]
  i=readRDS(g)
  input_umap = t(i[,2:ncol(i)])
  
  set.seed(51294)
  umap_df <- umap(input_umap, n_neighbors = 50, learning_rate = 0.5, init = "spectral", n_components = 2 )
  
  colnames(umap_df)=c('UMAP1', 'UMAP2')

  saveRDS(umap_df, paste0('Discretizations/GBM/umap_', name, '.rds') )

  labels = kmeans(umap_df, centers = 2)
  labels2 = kmeans(umap_df, centers = 7)
  
  
  color = subset(annotation, sampleID %in%rownames(input_umap))
  color = color[order(match(color$sampleID, rownames(input_umap))),]
  
  p1 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=color$cell_type))+geom_point()+theme_void()
  p4 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=factor(labels2$cluster)))+geom_point()+theme_void()+scale_color_brewer(palette = "Set2")
  p2 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=color$neoplastic))+geom_point()+theme_void()
  p3 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=factor(labels$cluster)))+geom_point()+theme_void()+scale_color_brewer(palette = "Set2")
  
  ari = c(adjustedRandIndex(color$cell_type, labels2$cluster), adjustedRandIndex(color$neoplastic, labels$cluster))
  ARIS = c(ARIS, ari)
  
  pdf(paste0('Discretizations/GBM/umap_', name, '.pdf'))
  grid.arrange(p1,p4,p2,p3)
  dev.off()
}

df = data.frame(matrix(unlist(ARIS), ncol = 2, byrow = T))

df$nclasses = 2:8

colnames(df)[1:2] = c('ARI_cell_type', 'ARI_neplastic')

saveRDS(df, 'Discretizations/GBM/ARI_gbm_discretizations.rds')

colors <- c("ARI_cell_type" = "blue", "ARI_neplastic" = "red")
ggplot(df)+
  geom_line(aes(x=nclasses, y=ARI_cell_type, color='ARI_cell_type'))+
  geom_line(aes(x=nclasses, y=ARI_neplastic, color='ARI_neplastic'))+
  theme_minimal()










#PROSTATE =====================
f <-  list.files(path='Discretizations/PROSTATE/',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
indx=1
distances_prostate = list()
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  distances_prostate = c(distances_prostate, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_prostate_bim_posterior9.pdf')
pdf.options(width =10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()

#DEVELOPMENT =====================
f <-  list.files(path='Discretizations/DEVELOPMENT/',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
indx=1
distances_development = list()
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  distances_development = c(distances_development, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_development_bim_posterior9.pdf')
pdf.options(width =10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()


#TONSIL =====================
f <-  list.files(path='Discretizations/TONSIL/',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
indx=1
distances_tonsil = list()
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  distances_tonsil = c(distances_tonsil, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_tonsil_bim_posterior9.pdf')
pdf.options(width =10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()

#All data ===========

distances = data.frame(gbm = unlist(distances_gbm),
                       prostate = unlist(distances_prostate), 
                       development = unlist(distances_development),
                       tonsil = unlist(distances_tonsil))
distances$type = c('2ECs', '3ECs', '4ECs', '5ECs', '6ECs', '7ECs', '8ECs')

saveRDS(distances,'Discretizations/distances_EC3to8alldatasets_posterior9.rds')

pdf('Figures/distances_EC3to8alldatasets_posterior9.pdf', width = 5, height = 3)
ggplot(subset(melt(distances), type!='2ECs'))+
  #geom_boxplot(aes(x=type, y=abs(value)))+
  geom_line(aes(x=type, y=abs(value), group = variable, color=variable))+
  theme_minimal()+
  scale_color_manual(values = c('#88CCEE','#CC6677', '#DDCC77', '#44AA99')) 
dev.off() 



# 
# mdb = readRDS(file = '~/Desktop/PHD/SC_projects/scGSECA/Results/medulloblastoma/tpm_filtered1TPM_medulloblastoma.rds')
# mdb_group34 = readRDS('~/Desktop/PHD/SC_projects/scGSECA/Results/medulloblastoma/group_3_4_expression_matrix.rds')
# 
# mdb = mdb[,(colnames(mdb)%in%colnames(mdb_group34))]
# mdb = mdb[, match(colnames(mdb_group34)[2:2236], colnames(mdb))]
# 
# suggestions = readRDS(file = '~/Desktop/PHD/SC_projects/scGSECA/Results/medulloblastoma/DF_allParameters_boot10_tpm_filtered1TPM_medulloblastoma.rds')
# 
# suggestions = subset(suggestions, n_comp!= 3)
# 
# res_BIC = subset(suggestions, selection == T) %>% group_by(boot, sampleID)  %>% slice_min(BIC)
# 
# res_BIC = as.data.frame(res_BIC)
# 
# res_BIC = res_BIC %>% group_by(sampleID) %>% mutate(mfs_model=names(which.max(table(n_comp))))
# 
# selection = res_BIC %>% group_by(sampleID) %>% slice(1)
# 
# #prendo solo 500 cellule per velocizzare 
# sugg.list = subset(selection, mfs_model == 2) 
# sugg.list = subset(selection, sampleID %in%colnames(mdb))
# 
# 
# mdb_reduced = mdb[,colnames(mdb)%in%sugg.list$sampleID]
# mdb_reduced = mdb[,match(sugg.list$sampleID, colnames(mdb))]
# 
# sugg.list = split(as.data.frame(sugg.list), seq(nrow(sugg.list)))
# 
# reference = readRDS( '/Volumes/Dexter/REFERENCES/reference_hg19_GRCh37_proteincoding_lengths.rds' )
# pt_genes = subset(reference, gene_type=="protein_coding")
# 
# mdb_reduced=mdb_reduced[which(rownames(mdb_reduced)%in%pt_genes$gene_name), ]
# pt_genes = pt_genes[which(pt_genes$gene_name%in%rownames(mdb_reduced)),]
# pt_genes = pt_genes[!(duplicated(pt_genes$gene_name)),]
# 
# pt_genes = pt_genes[order(match(pt_genes$gene_name, rownames(mdb_reduced))),]
# mdb_reduced = cbind.data.frame(pt_genes$gene_id, mdb_reduced[,])
# 
# colnames(mdb_reduced)[1] = "ensembl_gene_id"

#****MOOVED to 02_config_discretize_bimodals.R========
# expr_mdb_reduced <- get_expression_dataset(M = mdb_reduced , L = rep('v', ncol(mdb_reduced)-1), gene_symbol = "ensembl_gene_id", annot=NULL)
# 
# pl = read.gmt.file("~/Documents/BACKUP_2021/sarcomi/Data/cereda.158.KEGG.gmt")
# geneset <- prepare_pl(pl, expr_mdb_reduced, annot = NULL)
# 
# 
# 
# 
# #2 CLASSI ================================================================
# set_expression_class_on_posterior2classes <- function(x
#                                                , posterior_cutoff=.9
#                                                , nClass='Class2_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass2_bimodals <- function(x, ...)
# {
#   # Define 2 expression classes
#   message(" -- # 2 classes (NE, E)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   
#   x$expr_class [ which(x$expr_class!='NE' ) ] = 'E'
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','E'))
#   
#   return(x)
# }
# 
# 
# 
# 
# 
# 
# #3 CLASSI ================================================================
# set_expression_class_on_posterior3classes <- function(x
#                                                        , posterior_cutoff=.9
#                                                        , nClass='Class3_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass3_bimodals <- function(x, ...)
# {
#   # Define 3 expression classes
#   message(" -- # 3 classes (NE, LE, HE)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   qt = quantile(subset(x, expr_class=='ME')$log_value)
#   
#   x$expr_class [ which(x$expr_class=='ME' & x$log_value<qt["50%"] ) ] = 'LE'
#   x$expr_class [ which(x$expr_class=='ME' & x$log_value>=qt["50%"] ) ] = 'HE'
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','LE','HE'))
#   
#   return(x)
# }
# 
# #4 CLASSI ================================================================
# set_expression_class_on_posterior4classes <- function(x
#                                                        , posterior_cutoff=.9
#                                                        , nClass='Class4_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass4_bimodals <- function(x, ...)
# {
#   # Define 4 expression classes
#   message(" -- # 4 classes (NE, LE, ME, HE)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE'))
#   
#   return(x)
# }
# 
# #5 CLASSI ================================================================
# set_expression_class_on_posterior5classes <- function(x
#                                                        , posterior_cutoff=.9
#                                                        , nClass='Class5_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass5_bimodals <- function(x, ...)
# {
#   # Define 5 expression classes
#   message(" -- # 5 classes (NE, LE, ME, HE1, HE2)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   qt = quantile(subset(x, expr_class=='HE')$log_value)
#   
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["50%"] ) ] = 'HE1'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["50%"]) ] = 'HE2'
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','LE', 'ME','HE1', 'HE2'))
#   
#   return(x)
# }
# 
# 
# #6 CLASSI ================================================================
# set_expression_class_on_posterior6classes <- function(x
#                                                        , posterior_cutoff=.9
#                                                        , nClass='Class6_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass6_bimodals <- function(x, ...)
# {
#   # Define 6 expression classes
#   message(" -- # 6 classes (NE, LE, ME, HE1, HE2, HE3)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   qt = quantile(subset(x, expr_class=='HE')$log_value, seq(0,1,0.33))
#   
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["33%"] ) ] = 'HE1'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["33%"] & x$log_value<=qt["66%"]) ] = 'HE2'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["66%"]) ] = 'HE3'
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','LE', 'ME','HE1', 'HE2', 'HE3'))
#   
#   return(x)
# }
# 
# 
# #7 CLASSI ================================================================
# set_expression_class_on_posterior7classes <- function(x
#                                                , posterior_cutoff=.9
#                                                , nClass='Class7_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass7_bimodals <- function(x, ...)
# {
#   # Define 7 expression classes
#   message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   qt = quantile(subset(x, expr_class=='HE')$log_value)
#   
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["25%"] ) ] = 'HE1'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["25%"] & x$log_value<=qt["50%"]) ] = 'HE2'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["50%"] & x$log_value<=qt["75%"]) ] = 'HE3'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["75%"] ) ] = 'HE4'
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE1','HE2','HE3','HE4'))
#   
#   return(x)
# }
# 
# 
# #8 CLASSI ================================================================
# set_expression_class_on_posterior8classes <- function(x
#                                                       , posterior_cutoff=.9
#                                                       , nClass='Class8_bimodals')
# {
#   setFunc <- get(grep(nClass, ls(pos = 1), value = T))
#   x <- setFunc(x, posterior_cutoff)
#   return(x)
# }
# 
# 
# setExpressionClass8_bimodals <- function(x, ...)
# {
#   # Define 8 expression classes
#   message(" -- # 8 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4)")
#   x <- assignToComp2(x, ne=T, ...)
#   
#   qt = quantile(subset(x, expr_class=='HE')$log_value)
#   qtl = quantile(subset(x, expr_class=='LE')$log_value)
#   
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["25%"] ) ] = 'HE1'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["25%"] & x$log_value<=qt["50%"]) ] = 'HE2'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["50%"] & x$log_value<=qt["75%"]) ] = 'HE3'
#   x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["75%"] ) ] = 'HE4'
#   
#   x$expr_class [ which(x$expr_class=='LE' & x$log_value<=qtl["50%"] ) ] = 'LE1'
#   x$expr_class [ which(x$expr_class=='LE' & x$log_value>qtl["50%"] ) ] = 'LE2'
#   
#   x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2','ME','HE1','HE2','HE3','HE4'))
#   
#   return(x)
# }
# 
# 
# 
# 
# get_mixture_expr_class_bimodals_PROVA <- function(rna
#                                                   , sugg.list #+++++++++++++
#                                                   , ne_value=0.0
#                                                   , NCLASS= 2          #MODIFICA IN BASE AL N CLASSI
#                                                   , ncor=2){
#   
#   nClass = paste0('Class', NCLASS, '_bimodals')
#   
#   message(" === FMM and DD === \n",
#           "[*] NE threshold: "                , ne_value, "\n",
#           "[*] Number of Expression Classes: ", nClass  , "\n",
#           " -- Parallelizing "                , ncor    , " cores ...")
#   
#   samples <- unique(rna[ ,c("SampleID", "type")])
#   samples <- unrowname(samples)
#   rna <- rna[ ,c("SampleID", "geneID", "value")]
#   
#   rna$log_value <- NA
#   rna$log_value[which(rna$value>ne_value)] <- log2(rna$value[which(rna$value>ne_value)])
#   
#   message("[*] FMM Getting thresholds ...")
#   
#   l <- dlply(rna[,c("SampleID","geneID", "log_value")], ~SampleID,
#              function(x) x[,c("geneID","log_value")])
#   
#   if(.Platform$OS.type=="unix"){
#     # on unix-like architectures
#     l <- mcmapply(function(x,y){ #++++++++++++++
#       tryCatch(GMM_posterior_bimodals(x,y), error = function(x) return(NA))
#     }
#     , mc.silent = T, mc.cores = ncor, x=l, y=sugg.list, SIMPLIFY = F
#     )
#   } else {
#     # on other OS, e.g. Windows
#     sfInit(parallel=TRUE, cpus=ncor, type="SOCK")
#     sfLibrary(mixtools)
#     sfLibrary(plyr)
#     sfExport(list = c('GMM_posterior'))
#     sfClusterSetupRNG()
#     l <- sfLapply(l, function(x){
#       tryCatch(GMM_posterior_bimodals(x), error = function(x) return(NA))
#     }
#     )
#     sfStop()
#   }
#   
#   n_na <-  length(which(is.na(l)))
#   if ( n_na != 0 ) {
#     warning(paste0(" -- Excluding ", n_na," samples not fitted by the mixture"))
#     nm <- names(which(is.na(l)))
#     l[which(is.na(l))] <- NULL
#     samples <- samples[!samples[, "SampleID"]%in%nm, ]
#   }
#   
#   stats <- lapply(l, function(x) x[1,c('mean1','mean2','st1','st2','lambda1','lambda2')])
#   stats <- do.call(rbind,stats)
#   stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID),])
#   stats <- unrowname(stats)
#   
#   message("[*] DD Setting expression classes ...")
#   l <- lapply(l, function(x) x[,!colnames(x)%in%c('st1','st2', 'lambda1','lambda2')]) #++++++++'mean1','mean2', 'mean3',
#   function_to_apply = get(paste0('set_expression_class_on_posterior', NCLASS , 'classes'))
#   l <- suppressMessages(lapply_pb(l, function_to_apply, posterior_cutoff=.9, nClass=nClass))   #MODIFICA IN BASE AL N CLASSI
#   
#   # rna <- do.call("rbind", l)
#   
#   return(list( 'expr_class'=l
#                ,'mixture_model'=stats))
# }

#PROVA_mdb_original ==========================================================================================
expr_prova2  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 2)

expr_prova3  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 3)

expr_prova4  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 4)

expr_prova5  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 5)

expr_prova6  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 6)

expr_prova7  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 7)

expr_prova8  = get_mixture_expr_class_bimodals_PROVA(expr_prova, sugg.list2, ne_value = 0.01, NCLASS = 8)

plots=list()
indx=1

for (i in list(expr_prova2, expr_prova3, expr_prova4, expr_prova5, expr_prova6, expr_prova7, expr_prova8)){
  
  
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('~/Desktop/PHD/SC_projects/scGSECA/Results/EC_2to8_medulloblastoma.pdf')
pdf.options(width = 9, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()


#PROVA_mdb_tpmgreater1 ==========================================================================================
expr_prova2  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 2)

expr_prova3  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 3)

expr_prova4  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 4)

expr_prova5  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 5)

expr_prova6  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 6)

expr_prova7  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 7)

expr_prova8  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 8)

plots=list()
indx=1

for (i in list(expr_prova2, expr_prova3, expr_prova4, expr_prova5, expr_prova6, expr_prova7, expr_prova8)){
  
  
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    annotate("text", x = 1, y = 1000, label = round(distance), color='red')+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('~/Desktop/PHD/SC_projects/scGSECA/Results/EC_2to8_medulloblastomafilt1.pdf')
pdf.options(width = 9, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()


#PROVA_mdb_tpmgreater1_group3_4 ==========================================================================================
expr_prova2  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 2)
saveRDS(expr_prova2, 'expressionObj_2EC__medulloblastomafilt1.rds')

expr_prova3  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 3)
saveRDS(expr_prova3, 'expressionObj_3EC__medulloblastomafilt1.rds')

expr_prova4  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 4)
saveRDS(expr_prova4, 'expressionObj_4EC__medulloblastomafilt1.rds')

expr_prova5  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 5)
saveRDS(expr_prova5, 'expressionObj_5EC__medulloblastomafilt1.rds')

expr_prova6  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 6)
saveRDS(expr_prova6, 'expressionObj_6EC__medulloblastomafilt1.rds')

expr_prova7  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 7)
saveRDS(expr_prova7, 'expressionObj_7EC__medulloblastomafilt1.rds')

expr_prova8  = get_mixture_expr_class_bimodals_PROVA(expr_mdb_reduced, sugg.list, ne_value = 0.01, NCLASS = 8)
saveRDS(expr_prova8, 'expressionObj_8EC__medulloblastomafilt1.rds')

plots=list()
indx=1

for (i in list(expr_prova2, expr_prova3, expr_prova4, expr_prova5, expr_prova6, expr_prova7, expr_prova8)){
  
  
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    annotate("text", x =1 , y = 1000, label = round(distance), color='red')+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('~/Desktop/PHD/SC_projects/scGSECA/Results/EC_2to8_medulloblastoma_group3_4_filt1.pdf')
pdf.options(width = 9, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()















cell = mdb_reduced[,47]
cell = log2(cell)
cell = cell[is.finite(cell)]
plot(density(cell))

sugg.list2[[46]]

# #gbm 
# 
# expr_gbm <- get_expression_dataset(M = gbm_bimodals , L = gbm_anno, gene_symbol = "ensembl_gene_id", annot=NULL)
# sugg.list_gbm = split(as.data.frame(gbm_suggestions_bimodals), seq(nrow(gbm_suggestions_bimodals)))
# 
# expr_gbm2  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 2)
# 
# expr_gbm3  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 3)
# 
# expr_gbm4  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 4)
# 
# expr_gbm5  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 5)
# 
# expr_gbm6  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 6)
# 
# expr_gbm7  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 7)
# 
# expr_gbm8  = get_mixture_expr_class_bimodals_PROVA(expr_gbm, sugg.list_gbm, ne_value = 0.01, NCLASS = 8)
# 
# plots_gbm=list()
# indx=1
# 
# for (i in list(expr_gbm2, expr_gbm3, expr_gbm4, expr_gbm5, expr_gbm6, expr_gbm7, expr_gbm8)){
#   
#   
#   
#   class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
#   
#   class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
#                                           mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
#                                           sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
#   
#   
#   plots_gbm[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
#     geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
#     geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
#     theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
#     ggtitle('Number of genes for class - bimodal cells')
#   
#   indx=indx+1}




#GBMposterior7 ===========================================================================================================

M = readRDS(file = '~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA/gbm_TPM_proteincoding.rds')
#M = readRDS('/scratchnet/cgb/SC/Data/gbm_TPM_proteincoding.rds') PERALTA


suggestions = readRDS('ParameterSuggestions_boot10_gbm_TPM_proteincoding.rds')
#suggestions = readRDS('/scratchnet/cgb/SC/GBM_ultima_prova/gbm_TPM_proteincoding/ParameterSuggestions_boot10_gbm_TPM_proteincoding.rds') PERALTA
suggestions = suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]


annotazione = readRDS('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/annotations_gbm_TPM_proteincoding.rds')
#annotazione = readRDS('/scratchnet/cgb/SC/GBM_ultima_prova/annotations_gbm_TPM_proteincoding.rds') PERALTA

#use annotation neoplastic - non neoplastic, CASE = Neoplastic and CNTR = other cell types
L = rep('CNTR', ncol(M)-1)
L[annotazione$cell_type == 'Neoplastic'] = 'CASE'


unimodals = which(suggestions$mfs_model == 1) 
bimodals = which(suggestions$mfs_model == 2)

#_gbm_UNIMODALS ======================
M_uni = M[,c(1, (unimodals+1))]
#sugg_uni = suggestions[unimodals,]
#sugg_uni = split(as.data.frame(sugg_uni), seq(nrow(sugg_uni)))
L_uni = L[unimodals]

source('../Scripts_discretization/02_config_discretize_gaussians.R') #PERALTA

expr_uni = get_expression_dataset(M = M_uni , L = L_uni, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') #PERALTA
geneset <- prepare_pl(pl, expr_uni, annot = NULL)

for (i in 2:8){ 
  
  df_name = 'gbm_post7'
  expr  = get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01, NCLASS = i, posterior.cutoff=0.7)
  saveRDS(expr, paste0('expressionObj_uni', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('discretized_exprMatr_uni', i, 'EC_', df_name, '.rds') )
  
}

#_gbm_BIMODALS ========================
M_bi = M[,c(1, (bimodals+1))]
sugg_bi = suggestions[bimodals,]
sugg_bi = split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
L_bi = L[bimodals]

source('../Scripts_paper/02_config_discretize_bimodals.R')
#source('../Scripts_discretization/02_config_discretize_bimodals.R')  PERALTA

expr_bi = get_expression_dataset(M = M_bi , L = L_bi, gene_symbol = "ensembl_gene_id", annot=NULL)
pl = read.gmt.file("~/Documents/BACKUP_2021/sarcomi/Data/cereda.158.KEGG.gmt")
#pl = read.gmt.file('/scratchnet/cgb/SC/Data/cereda.158.KEGG.gmt') PERALTA
geneset <- prepare_pl(pl, expr_bi, annot = NULL)

for (i in 2:8){ 
  
  df_name = 'gbm_post7'
  
  expr  = get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi, ne_value = 0.01, NCLASS = i, posterior.cutoff=0.7)
  saveRDS(expr, paste0('posterior7/expressionObj_bim', i, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr$expr_class)
  list_samples = lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('posterior7/discretized_exprMatr_bim', i, 'EC_', df_name, '.rds') )
}




#plot results

f <-  list.files(path='Discretizations/GBM/posterior7',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
distances_gbm = list()
indx=1
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  
  distances_gbm = c(distances_gbm, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_gbm_bim_posterior7.pdf')
pdf.options(width = 10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()


f <-  list.files(path='Discretizations/GBM/posterior7',
                 recursive=F,
                 pattern="discretized_exprMatr_bim", 
                 full.names=T)
plots=list()
ARIS = list()
annotation = readRDS('/Volumes/Dexter/Datasets/Smart-seq/GBM_darmanis2017/annotations_gbm_TPM_proteincoding.rds')

for (g in f){
  
  name <- str_match(g, "Discretizations/GBM/posterior7/\\s*(.*?)\\s*.rds")[,2]
  i=readRDS(g)
  input_umap = t(i[,2:ncol(i)])
  
  set.seed(51294)
  umap_df <- umap(input_umap, n_neighbors = 50, learning_rate = 0.5, init = "spectral", n_components = 2 )
  
  colnames(umap_df)=c('UMAP1', 'UMAP2')
  
  saveRDS(umap_df, paste0('Discretizations/GBM/posterior7/umap_', name, '.rds') )
  
  labels = kmeans(umap_df, centers = 2)
  labels2 = kmeans(umap_df, centers = 7)
  
  
  color = subset(annotation, sampleID %in%rownames(input_umap))
  color = color[order(match(color$sampleID, rownames(input_umap))),]
  
  p1 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=color$cell_type))+geom_point()+theme_void()
  p4 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=factor(labels2$cluster)))+geom_point()+theme_void()+scale_color_brewer(palette = "Set2")
  p2 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=color$neoplastic))+geom_point()+theme_void()
  p3 = ggplot(as.data.frame(umap_df), aes(x=UMAP1, y=UMAP2, color=factor(labels$cluster)))+geom_point()+theme_void()+scale_color_brewer(palette = "Set2")
  
  ari = c(adjustedRandIndex(color$cell_type, labels2$cluster), adjustedRandIndex(color$neoplastic, labels$cluster))
  ARIS = c(ARIS, ari)
  
  pdf(paste0('Discretizations/GBM/posterior7/umap_', name, '.pdf'))
  grid.arrange(p1,p4,p2,p3)
  dev.off()
}

df = data.frame(matrix(unlist(ARIS), ncol = 2, byrow = T))

df$nclasses = 2:8

colnames(df)[1:2] = c('ARI_cell_type', 'ARI_neplastic')

saveRDS(df, 'Discretizations/GBM/posterior7/ARI_gbm_discretizations.rds')

colors <- c("ARI_cell_type" = "blue", "ARI_neplastic" = "red")
ggplot(df)+
  geom_line(aes(x=nclasses, y=ARI_cell_type, color='ARI_cell_type'))+
  geom_line(aes(x=nclasses, y=ARI_neplastic, color='ARI_neplastic'))+
  theme_minimal()


#PROSTATEposterior8 =========================================


f <-  list.files(path='Discretizations/PROSTATE/posterior8',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
distances_prostate = list()
indx=1
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_prostate = c(distances_prostate, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('')
  
  indx=indx+1}

pdf('Figures/EC_2to8_prostate_bim_posterior8.pdf')
pdf.options(width = 21, height = 3)
grid.arrange(plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[8]],
             plots[[1]], nrow=1
             )

dev.off()


#GBM_posterior8 ======================

f <-  list.files(path='Discretizations/GBM/posterior8',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
distances_gbm = list()
indx=1
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_gbm = c(distances_gbm, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('')
  
  indx=indx+1}

pdf('Figures/EC_2to8_gbm_bim_posterior8.pdf')
pdf.options(width = 21, height = 3)
grid.arrange(plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[8]],
             plots[[1]], nrow=1)

dev.off()

#DEVELOPMENT_posterior8 ======================

f <-  list.files(path='Discretizations/DEVELOPMENT/posterior8',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
distances_development = list()
indx=1
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_development = c(distances_development, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_development_bim_posterior8.pdf')
pdf.options(width = 10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()


#TONSIL_posterior8 ======================

f <-  list.files(path='Discretizations/TONSIL/posterior8',
                 recursive=F,
                 pattern="expressionObj_bi", 
                 full.names=T)
plots=list()
distances_tonsil = list()
indx=1
for (g in f){
  
  i=readRDS(g)
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_tonsil = c(distances_tonsil, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('Number of genes for class - bimodal cells')
  
  indx=indx+1}

pdf('Figures/EC_2to8_tonsil_bim_posterior8.pdf')
pdf.options(width = 10, height = 7)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]])

dev.off()





#All_data_post8 ===========

distances = data.frame(gbm = unlist(distances_gbm),
                       prostate = unlist(distances_prostate), 
                       development = unlist(distances_development),
                       tonsil = unlist(distances_tonsil))
distances$type = c('2ECs', '3ECs', '4ECs', '5ECs', '6ECs', '7ECs', '8ECs')

saveRDS(distances,'Discretizations/distances_EC3to8alldatasets_posterior8.rds')

proportions = readRDS('Proportion_unimod_bimod.rds')



for_plot = subset(melt(distances), type!='2ECs')
for (i in 1:nrow(for_plot)){
  for_plot$prop_bim[i] = proportions[which(proportions$data==for_plot$variable[i] & proportions$variabl == 'bimodals'), 'value']
}


pdf('Figures/distances_EC3to8alldatasets_posterior9.pdf', width = 5, height = 3)
ggplot(for_plot)+
  #geom_boxplot(aes(x=type, y=abs(value)), color='gray')+
  geom_point(aes(x=type, y=abs(value), group = variable, color=variable, size = prop_bim), alpha=0.80)+#alpha=0.95
  #geom_line(aes(x=type, y=abs(value), group = variable, color=variable))+
  theme_minimal()+theme(panel.grid.major.x = element_blank() )+
  scale_color_manual(values = c('#88CCEE','#CC6677', '#DDCC77', '#44AA99')) 
dev.off() 




#ATTENZIONE###############################################
#___Discretizzazioni tutte stesso fit ===========================
#ogni volta il fit cambiando leggermente rendeva la suddivisione in classi non paragonabili direttamente
#prendo uno dei fit e discretizzo a posteriori secondo vari criteri sino a 10 classi, calcolo le distanze come 


get_mixture_expr_class_bimodals_senzaFIT <- function(exprOBJ
                                                     , NCLASS= 2          #MODIFICA IN BASE AL N CLASSI
                                                     , ncor=2
                                                     , posterior.cutoff = 0.8){
  
  l=exprOBJ$expr_class
  
  nClass = paste0('Class', NCLASS, '_bimodals')
  
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[,!colnames(x)%in%c('st1','st2', 'lambda1','lambda2')]) #++++++++'mean1','mean2', 'mean3',
  function_to_apply = get(paste0('set_expression_class_on_posterior', NCLASS , 'classes'))
  l <- suppressMessages(lapply_pb(l, function_to_apply, posterior_cutoff=posterior.cutoff, nClass=nClass))   #MODIFICA IN BASE AL N CLASSI
  
  # rna <- do.call("rbind", l)
  
  return(list( 'expr_class'=l
               ,'mixture_model'= exprOBJ$mixture_model))}


#GBM_posterior8NF ======================

i=readRDS('Discretizations/GBM/posterior8/expressionObj_bim2EC_gbm_post8.rds')

plots=list()
distances_gbm = list()
indx=1
for (c in 2:10){
  
  
  i = get_mixture_expr_class_bimodals_senzaFIT(i, NCLASS = c, ncor=2, posterior.cutoff=0.8)
  
  saveRDS(i, paste0('Discretizations/GBM/posterior8/NF/expressionObj_bim', c, 'EC_NF_gbm.rds'))
  
  names_samples = names(i$expr_class)
  list_samples = lapply(i$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('Discretizations/GBM/posterior8/NF/discretized_exprMatr_bim', c, 'EC_NF_gbm.rds') )
  
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_gbm = c(distances_gbm, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('')
  
  indx=indx+1}

pdf('Figures/EC_2to10_gbm_bim_posterior8_NF.pdf')
pdf.options(width = 21, height = 3)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[8]], nrow=1)

dev.off()





#DEVELOPMENT_posterior8NF ======================

i=readRDS('Discretizations/DEVELOPMENT/posterior8/expressionObj_bim2EC_development_post8.rds')

plots=list()
distances_development = list()
indx=1
for (c in 2:10){
  
  
  i = get_mixture_expr_class_bimodals_senzaFIT(i, NCLASS = c, ncor=2, posterior.cutoff=0.8)
  
  saveRDS(i, paste0('Discretizations/DEVELOPMENT/posterior8/NF/expressionObj_bim', c, 'EC_NF_development.rds'))
  
  names_samples = names(i$expr_class)
  list_samples = lapply(i$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('Discretizations/DEVELOPMENT/posterior8/NF/discretized_exprMatr_bim', c, 'EC_NF_development.rds') )
  
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_development = c(distances_development, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('')
  
  indx=indx+1}

pdf('Figures/EC_2to10_development_bim_posterior8_NF.pdf')
pdf.options(width = 21, height = 3)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[8]], nrow=1)

dev.off()




#PROSTATE_posterior8NF ======================

i=readRDS('Discretizations/PROSTATE/posterior8/expressionObj_bim2EC_prostate_post8.rds')

plots=list()
distances_prostate = list()
indx=1
for (c in 2:10){
  
  
  i = get_mixture_expr_class_bimodals_senzaFIT(i, NCLASS = c, ncor=2, posterior.cutoff=0.8)
  
  saveRDS(i, paste0('Discretizations/PROSTATE/posterior8/NF/expressionObj_bim', c, 'EC_NF_prostate.rds'))
  
  names_samples = names(i$expr_class)
  list_samples = lapply(i$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('Discretizations/PROSTATE/posterior8/NF/discretized_exprMatr_bim', c, 'EC_NF_prostate.rds') )
  
  
  
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_prostate = c(distances_prostate, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('')
  
  indx=indx+1}

pdf('Figures/EC_2to10_prostate_bim_posterior8_NF.pdf')
pdf.options(width = 21, height = 3)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[8]], nrow=1)

dev.off()


#TONSIL_posterior8NF ======================

i=readRDS('Discretizations/TONSIL/posterior8/expressionObj_bim2EC_tonsil_post8.rds')

plots=list()
distances_tonsil = list()
indx=1
for (c in 2:10){
  
  
  i = get_mixture_expr_class_bimodals_senzaFIT(i, NCLASS = c, ncor=2, posterior.cutoff=0.8)
  
  saveRDS(i, paste0('Discretizations/TONSIL/posterior8/NF/expressionObj_bim', c, 'EC_NF_tonsil.rds'))
  
  names_samples = names(i$expr_class)
  list_samples = lapply(i$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn'] 
  return(x[,1:2])})
  
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  rownames(discretized_matrix) <- discretized_matrix[,1]
  
  
  discretized_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  
  saveRDS(discretized_matrix, paste0('Discretizations/TONSIL/posterior8/NF/discretized_exprMatr_bim', c, 'EC_NF_tonsil.rds') )
  
  class_popul_prova = ldply(i$expr_class, function(x){ return(table(x$expr_class))}) 
  
  class_popul_summary_prova = data.frame( class=factor(colnames(class_popul_prova)[2:(ncol(class_popul_prova))], levels = colnames(class_popul_prova)[2:(ncol(class_popul_prova))]), 
                                          mean=colMeans(class_popul_prova[2:(ncol(class_popul_prova))]),
                                          sd=colSds (as.matrix(class_popul_prova[2:(ncol(class_popul_prova))])))
  
  for.distance = subset(class_popul_summary_prova, class!='NE')
  #distance = (max(for.distance$mean)-for.distance[which.max(for.distance$mean),'sd'])-(min(for.distance$mean)-for.distance[which.min(for.distance$mean),'sd'])
  distance = (max(for.distance$mean))-(min(for.distance$mean))
  
  distances_tonsil = c(distances_tonsil, distance)
  
  plots[[indx]] = ggplot(subset(class_popul_summary_prova, class!='NE'), aes(x=factor(class), y=mean)) + 
    geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'orange3') +
    geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
    theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
    ggtitle('')
  
  indx=indx+1}

pdf('Figures/EC_2to10_tonsil_bim_posterior8_NF.pdf')
pdf.options(width = 21, height = 3)
grid.arrange(plots[[2]],
             plots[[3]],
             plots[[4]],
             plots[[5]],
             plots[[6]],
             plots[[7]],
             plots[[8]], nrow=1)

dev.off()

#All_data_post8 ===========

distances = data.frame(gbm = unlist(distances_gbm),
                       prostate = unlist(distances_prostate), 
                       development = unlist(distances_development),
                       tonsil = unlist(distances_tonsil))
distances$type = c('2ECs', '3ECs', '4ECs', '5ECs', '6ECs', '7ECs', '8ECs', '9ECs', '10ECs')

saveRDS(distances,'Discretizations/distances_EC3to10alldatasets_posterior8_NF.rds')

proportions = readRDS('Proportion_unimod_bimod.rds')



for_plot = subset(melt(distances), type!='2ECs')
for (i in 1:nrow(for_plot)){
  for_plot$prop_bim[i] = proportions[which(proportions$data==for_plot$variable[i] & proportions$variabl == 'bimodals'), 'value']
}


pdf('Figures/distances_EC3to10alldatasets_posterior8_NF.pdf', width = 5, height = 3)
ggplot(for_plot)+
  
  geom_point(aes(x=factor(type, levels=c('2ECs', '3ECs', '4ECs', '5ECs', '6ECs', '7ECs', '8ECs', '9ECs', '10ECs')), y=abs(value), group = variable, color=variable, size = prop_bim), alpha=0.80)+#alpha=0.95
  #geom_line(aes(x=type, y=abs(value), group = variable, color=variable))+
  geom_boxplot(aes(x=factor(type, levels=c('2ECs', '3ECs', '4ECs', '5ECs', '6ECs', '7ECs', '8ECs', '9ECs', '10ECs')), y=abs(value)), alpha=0.5)+
  theme_minimal()+theme(panel.grid.major.x = element_blank() )+xlab('')+ylab('Abs distance')+
  scale_color_manual(values = c('#88CCEE','#CC6677', '#DDCC77', '#44AA99')) 
dev.off() 




#geneCategories_discretization on new fits and new configs 
#run into folder /scratchnet/cgb/SC/cgb_epi on peralta
setwd('/hpcnfs/data/cgb_epi/scGSECA')
source('Scripts/scGSECA_general_config.R')
library(stringr)

options(stringsAsFactors=FALSE)

arguments=commandArgs(trailingOnly = TRUE)

DATADIR = arguments[1]

OUTDIR = arguments[2] 

NCOR = arguments[3]

#**Discretize data ===============================================================

# Required: M expression matrix (first column gene names), suggestions for fit by preprocessing step, L cell startification
# be aware to check if cells are in the same order !!!!

#with TPM_filter==========

f = list.files(path = DATADIR, pattern = 'TPM_proteincoding', full.names = T, recursive = F)

for (i in f){
  start.time <- Sys.time()
  df_name = str_match(i, "Data/\\s*(.*?)\\s*_TPM_pro")[,2]
  df_name = unlist(str_split(df_name,'_'))[1]
  
  if(df_name=='gbm'){df_name<- 'glioblastoma'}
  #df_name = str_match(i, "Desktop/\\s*(.*?)\\s*_TPM_pro")[,2]
  print(df_name)
  
  M = readRDS(i)
  
  M[M<1] <- 0
  
  M = M[ , colSums(is.na(M)) == 0]
  
  suggestion.file =  list.files(path = paste0('/scratchnet/cgb/SC/cgb_epi/preprocessing_0122/', df_name),
                                pattern = 'ParameterSuggestions_boot10_', full.names = T, recursive = T)
  
  # suggestion.file =  list.files(path = '/Users/lab03/Desktop/',
  #                               pattern = 'ParameterSuggestions_boot10_', full.names = T, recursive = F)

  suggestions = readRDS(suggestion.file)
  suggestions = suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]
  
  
  #unimodals = which(suggestions$mfs_model == 1) 
  unimodals = subset(suggestions, mfs_model == 1)$sampleID
  
  
  #bimodals = which(suggestions$mfs_model == 2)
  bimodals = subset(suggestions, mfs_model == 2)$sampleID
  
  #UNIMODALS ==
  message('Discretize UNIMODAL EXPRESSION PROFILES')
  
  source('Scripts/scGSECA_unimodal_config.R') 
  
  #M_uni = M[,c(1, (unimodals+1))]
  M_uni = M[,c('ensembl_gene_id', unimodals)]
  
  expr_uni = get_expression_dataset(M = M_uni , L = rep('CASE', ncol(M_uni)-1), gene_symbol = "ensembl_gene_id", annot=NULL)
  
  expr1  = get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01, nClass='Class7_gaussian', ncor=NCOR)
  saveRDS(expr1, paste0(OUTDIR, '/', 'expressionObj_uni', 7, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr1$expr_class)
  list_samples = lapply(expr1$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn']
  return(x[,1:2])})
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  discretized_numeric_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  saveRDS(discretized_matrix, paste0(OUTDIR, '/discretized_uni_', df_name, '.rds'))
  
  
  
  
  #BIMODALS ==
  message('Discretize BIMODAL EXPRESSION PROFILES')
  
  source('Scripts/scGSECA_bimodal_config.R')
  
  #M_bi = M[,c(1, (bimodals+1))]
  M_bi = M[,c('ensembl_gene_id', bimodals)]
  
  sugg_bi = subset(suggestions, sampleID%in%bimodals)
  sugg_bi = sugg_bi[order(match(sugg_bi$sampleID, colnames(M_bi)[2:ncol(M_bi)])),]
  
  sugg_bi = split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
  
  expr_bi = get_expression_dataset(M = M_bi , L = rep('CASE', ncol(M_bi)-1), gene_symbol = "ensembl_gene_id", annot=NULL)
  
  expr2  = get_mixture_expr_class_bimodals(expr_bi, sugg_bi, ne_value = 0.01, nClass='Class7_bimodals', ncor=NCOR)
  saveRDS(expr2, paste0(OUTDIR, '/','expressionObj_bim', 7, 'EC_', df_name, '.rds'))
  
  names_samples = names(expr2$expr_class)
  list_samples = lapply(expr2$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn']
  return(x[,1:2])})
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  discretized_numeric_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
  saveRDS(discretized_matrix, paste0(OUTDIR, '/discretized_bi_', df_name, '.rds'))
  
  
  end.time <- Sys.time()
  time.taken <- end.time - start.time
  print(time.taken)
  
} 





# g = list.files(path = '.',pattern = 'expressionObj', full.names = T, recursive = T)
# 
# for (i in g){
# 
#   df_name = str_match(i, "./\\s*(.*?)\\s*.rds")[,2]
#   a = readRDS(i)
# 
#   names_samples = names(a$expr_class)
#   list_samples = lapply(a$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
#   list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
#   list_samples = lapply(list_samples, function(x) {colnames(x)[2] <- x[1, 'new_clumn']
#   return(x[,1:2])})
#   discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
# 
#   discretized_numeric_matrix = cbind.data.frame(discretized_matrix$geneID, sapply(discretized_matrix[,2:ncol(discretized_matrix)], as.numeric))
#   saveRDS(discretized_matrix, paste0('./discretized_', df_name, '.rds'))
# 
# }







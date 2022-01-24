#!/usr/bin/env Rscript
#
# Run Gene Expression Class Discretization #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_discretization.R DATADIR SUGGESTION OUTDIR NCPU"

if(length(args)<4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
DATADIR    = args[1]
SUGGESTION = args[2]
OUTDIR     = args[3] 

NCPU = args[4]

# Src files/functions
source('Scripts/R/scGSECA_general_config.R')
source('Scripts/R/scGSECA_unimodal_config.R')
source('Scripts/R/scGSECA_bimodal_config.R')

get_discretized_matrix <- function(expr) 
{
  names_samples <- names(expr$expr_class)
  list_samples  <- lapply(expr$expr_class, function(x){x=x[,c('geneID', 'expr_class')]})
  list_samples  <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples  <- lapply(list_samples, function(x) 
  {
    colnames(x)[2] <- x[1, 'new_clumn']
    return(x[,1:2])
  }
  )
  discretized_matrix = Reduce(function(x,y) merge(x = x, y = y, by = "geneID"),  list_samples)
  
  return(discretized_matrix)
}

# Input files pattern
# with TPM_filter ---
pattern_expression_list  = "TPM_proteincoding"
pattern_expression_match = "Data/\\s*(.*?)\\s*_TPM_pro"
pattern_suggestion_list  = "ParameterSuggestions_boot10_"

# Discretization parameters 
NCLASS = 7
nclass_uni = paste0('Class',NCLASS,'_gaussian')
nclass_bi  = paste0('Class',NCLASS,'_bimodals')
ne_value   = 0.01
# 1. Discretize data ================================================

# Required: M expression matrix (first column gene names), 
# suggestions for fit by preprocessing step, L cell stratification.
# Be aware to check if cells are in the same order !!!!

# List gene expression files 
datasets <- list.files(path = DATADIR
                       , pattern = pattern_expression_list
                       , full.names = T
                       , recursive = F)

for (i in datasets){
  start.time <- Sys.time()
  dataset_name <- str_match(i, pattern_expression_match)[,2]
  dataset_name <- unlist(str_split(dataset_name,'_'))[1]
  message(" Dataset: ",dataset_name)
  
  # Read expression matrix
  M <- readRDS(i)
  M[M<1] <- 0 # Filter TPM > 1
  M <- M[ , colSums(is.na(M)) == 0]
  
  # Read suggestions
  suggestion.file <- list.files(path = paste0(SUGGESTION, "/",dataset_name)
                                , pattern = pattern_suggestion_list
                                , full.names = T
                                , recursive = T)

  suggestions <- readRDS(suggestion.file)
  suggestions <- suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])),]
  
  # Split unimodals/bimodals cell IDs
  unimodals <- subset(suggestions, mfs_model == 1)$sampleID
  bimodals  <- subset(suggestions, mfs_model == 2)$sampleID
  
# 1.1 UNIMODALS ====
  message('Discretize UNIMODAL EXPRESSION PROFILES')
  
  M_uni <- M[,c('ensembl_gene_id', unimodals)]
  
  expr_uni <- get_expression_dataset(M = M_uni 
                                     , L = rep('CASE', ncol(M_uni)-1)
                                     , gene_symbol = "ensembl_gene_id"
                                     , annot = NULL)
  # Expression class
  expr_class_uni <- get_mixture_expr_class_gaussian(expr_uni
                                                    , ne_value = ne_value
                                                    , nClass = nclass_uni
                                                    , ncor = NCPU)
  
  saveRDS(expr_class_uni, paste0(OUTDIR, '/', 'expressionObj_uni', 7, 'EC_', dataset_name, '.rds'))
  # Discretized matrix
  discretized_matrix <- get_discretized_matrix(expr)
  saveRDS(discretized_matrix, paste0(OUTDIR, '/discretized_uni_', dataset_name, '.rds'))
  
# 1.2 BIMODALS ====
  message('Discretize BIMODAL EXPRESSION PROFILES')
  
  M_bi <- M[,c('ensembl_gene_id', bimodals)]
  
  sugg_bi <- subset(suggestions, sampleID%in%bimodals)
  sugg_bi <- sugg_bi[order(match(sugg_bi$sampleID, colnames(M_bi)[2:ncol(M_bi)])),]
  sugg_bi <- split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
  expr_bi <- get_expression_dataset(M = M_bi
                                    , L = rep('CASE', ncol(M_bi)-1)
                                    , gene_symbol = "ensembl_gene_id"
                                    , annot = NULL)
  # Expression class
  expr_class_bi  <- get_mixture_expr_class_bimodals(expr_bi
                                           , sugg_bi
                                           , ne_value = ne_value
                                           , nClass = nclass_bi
                                           , ncor = NCPU)
  
  saveRDS(expr_class_bi, paste0(OUTDIR, '/','expressionObj_bim', NCLASS, 'EC_', dataset_name, '.rds'))
  # Discretized matrix
  discretized_matrix <- get_discretized_matrix(expr)
  saveRDS(discretized_matrix, paste0(OUTDIR, '/discretized_bi_', dataset_name, '.rds'))
  
  end.time   <- Sys.time()
  time.taken <- end.time - start.time
  
  # Save elapsed time
  time_df <- data.frame("dataset"=dataset_name,"time_taken"=time.taken)
  write.table(time_df, file = paste0(OUTDIR, '/time_taken_', dataset_name, '.txt')
              , row.names = F
              , col.names = T
              , sep = "\t"
              , quote = F)
} 

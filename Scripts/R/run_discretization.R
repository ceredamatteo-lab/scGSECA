#!/usr/bin/env Rscript
#
# Run Gene Expression Class Discretization #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_discretization.R DATASET SUGGESTION OUTDIR NCPU FILTER_THR"

if(length(args)<4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
DATASET    = args[1]
SUGGESTION = args[2]
OUTDIR     = args[3] 

NCPU = args[4]
FILTER_THR = args[5]

# Src files/functions
source('Scripts/R/scGSECA_general_config.R')
source('Scripts/R/scGSECA_unimodal_config.R')
source('Scripts/R/scGSECA_bimodal_config.R')

# Input files pattern
# with TPM_filter ---
pattern_expression_match = "Data/\\s*(.*?)\\s*_TPM"

# Discretization parameters 
NCLASS = 7
nclass_uni = paste0('Class',NCLASS,'_gaussian')
nclass_bi  = paste0('Class',NCLASS,'_bimodals')
ne_value   = 0.01
# 1. Discretize data ================================================

# Required: M expression matrix (first column gene names), 
# suggestions for fit by preprocessing step, L cell stratification.
# Be aware to check if cells are in the same order !!!!

start.time <- Sys.time()
dataset_name <- str_match(DATASET, pattern_expression_match)[,2]
dataset_name <- unlist(str_split(dataset_name,'_'))[1]
message(" Dataset: ",dataset_name)

# Read expression matrix
M <- readRDS(DATASET)
if(!is.na(FILTER_THR) && FILTER_THR!="NA" && !is.null(FILTER_THR) &&  FILTER_THR!="NULL"){
  M[M<FILTER_THR] <- 0 # Filter TPM > 1  
}
M <- M[ , colSums(is.na(M)) == 0]

# Read suggestions
suggestions <- readRDS(SUGGESTION)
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

saveRDS(expr_class_uni, paste0(OUTDIR, '/', dataset_name, '/expression_obj_uni', NCLASS, 'EC.rds'))
# Discretized matrix
discretized_matrix_uni <- get_discretized_matrix(expr_class = expr_class_uni)
saveRDS(discretized_matrix_uni, paste0(OUTDIR, '/', dataset_name, '/discretized_mat_uni', NCLASS, 'EC.rds'))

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

saveRDS(expr_class_bi, paste0(OUTDIR, '/', dataset_name,'/expression_obj_bi', NCLASS, 'EC.rds'))
# Discretized matrix
discretized_matrix_bi <- get_discretized_matrix(expr_class = expr_class_bi)
saveRDS(discretized_matrix_bi, paste0(OUTDIR, '/', dataset_name, '/discretized_mat_bi', NCLASS, 'EC.rds'))

# 2. Save ====
# Complete expression object
expr_class_uni$mixture_model$mean2 <- NA
expr_class_uni$mixture_model$st2 <- NA
expr_class_uni$mixture_model$lambda2 <- NA

expr_class <- list("expr_class"=c(expr_class_uni$expr_class,expr_class_bi$expr_class)
                   ,"mixture_model"=rbind.data.frame(expr_class_uni$mixture_model[,colnames(expr_class_bi$mixture_model)]
                                                     ,expr_class_bi$mixture_model))

saveRDS(expr_class, paste0(OUTDIR, '/', dataset_name,'/expression_obj_', NCLASS, 'EC.rds'))
# Complete discretized matrix
nm_idx <- rownames(discretized_matrix_uni)
discretized_matrix <- cbind(discretized_matrix_uni[nm_idx,],discretized_matrix_bi[nm_idx,])
saveRDS(discretized_matrix, paste0(OUTDIR, '/', dataset_name, '/discretized_mat_', NCLASS, 'EC.rds'))

# Save elapsed time
end.time   <- Sys.time()
time.taken <- end.time - start.time
time_df <- data.frame("dataset"=dataset_name
                      ,"time_taken"=paste0(round(as.numeric(time.taken),4)
                                           ,attr(time.taken, "units")))
write.table(time_df, file = paste0(OUTDIR, '/', dataset_name, '/time_taken.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)

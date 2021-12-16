# Discretize datasets ---
args <- commandArgs(trailingOnly = T)
dataset <- as.character(args[1])
# dataset <- 'GSE136447'
# 0. Resources ----
# packages ---
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
suppressWarnings(suppressMessages(library(Matrix)))
# src ---
source('Scripts/02_config_discretize_gaussians.R')
source('Scripts/02_config_discretize_bimodals.R')

# paths ---
path_sce_obj <- paste0('Results/',dataset,'/sce.rds')
path_suggestions <- paste0('Results/',dataset,'/whole_transcriptome/ParameterSuggestions_boot10.rds')

# paths ---
path_results <-  paste0(dirname(path_sce_obj),"/whole_transcriptome")

if(!dir.exists(path_results)) dir.create(path_results, recursive = T)

# parameters ---
assay.var = "logcounts"
metadata_feature = NULL # "cell.type.ch1"
metadata_feature_value = NULL # "EPI"
NCORES  = 2
nboot = 10

# 1. Load dataset ----
sce <- readRDS(path_sce_obj)
suggestions <- readRDS(path_suggestions)
# sce <-sce[,1:20]
M <- assay(sce, assay.var)

# set case/cntr
L <- rep('CNTR', ncol(M))
if(!is.null(metadata_feature)) {
  L[which(sce[[metadata_feature]]==metadata_feature_value)] <- "CASE"
} else {
  message("[!] Setting random labels to run discretization")
  L[sample(1:length(L),floor(length(L)/2))] <- "CASE"
}

# 2. Run discretization ----
unimodals <- which(suggestions[match(colnames(M),suggestions$sampleID),]$mfs_model == 1) 
bimodals  <- which(suggestions[match(colnames(M),suggestions$sampleID),]$mfs_model == 2)

if(length(bimodals)>0) {
  message("[+] Run discretization - bimodals")
  M_bi <- M[,bimodals]
  L_bi <- L[bimodals]
  sugg_bi <- suggestions[match(colnames(M),suggestions$sampleID),][bimodals,]
  sugg_bi <- split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))
  
  # expr_bi <- get_expression_dataset(M = M_bi, L = L_bi, gene_symbol = "ensembl_gene_id", annot=NULL)
  # TO DO: rewrite get_expression_dataset
  expr_bi <- reshape2::melt(M)
  colnames(expr_bi) <- c('geneID', 'SampleID', 'value')
  expr_bi$type <- L[expr_bi$SampleID]
  
  expr  <- get_mixture_expr_class_bimodals_PROVA(expr_bi
                                                 , sugg_bi
                                                 , ne_value = 0
                                                 , log_transform = F
                                                 , NCLASS = 7)
  
  outfile <- paste0(path_results, "/mixture_expr_class_bimodals.rds")
  message(" -- saving results to: ", outfile)
  # saveRDS(expr, file = outfile)
}

if(length(unimodals)>0) {
  message("[+] Run discretization - unimodals")
}


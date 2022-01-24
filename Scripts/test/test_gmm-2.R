# Test
#01_EM ===
#__EVALUATION COMPONENTS ===
args <- commandArgs(trailingOnly = T)
path_sce_obj <- as.character(args[1])
# Resurces ----
# packages ---
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
suppressWarnings(suppressMessages(library(Matrix)))

# src ---
source('Scripts/01_preprocessing_FMM_component_analysis_internal_boot-2.R')
source("../GSECA/Scripts/config.R")

# paths ---
path_results <-  paste0(dirname(path_sce_obj),"/whole_transcriptome")

if(!dir.exists(path_results)) dir.create(path_results, recursive = T)

# parameters ---
assay.var = "logcounts"
NCORES    = 2
nboot     = 10

# 1. Load dataset ----
sce   <- readRDS(path_sce_obj)

m <- assay(sce, assay.var)
m <- Matrix(as.matrix(m), sparse = T)

# 2. Model dataset ---
# bootstrapping 
mm.gwc <- list()
for(i in 1:nboot){
  print(i)
  mm.gwc[[i]] = cbind.data.frame(type='GWC', mixture_information_criteria_for_eval(m, nc = NCORES))
  mm.gwc[[i]]$boot=i
}
saveRDS(mm.gwc, file=paste0(path_results,"/test_comp_boot",nboot,".rds"))


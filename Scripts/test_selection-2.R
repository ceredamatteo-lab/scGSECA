# Test
#02_SELECTION ===
#__ANALYSIS OF RESULTS and SELECTION ===
args <- commandArgs(trailingOnly = T)
path_test_comp_boot <- as.character(args[1])
# Resurces ----
# packages 
suppressWarnings(suppressMessages(library(dplyr)))
# src ---
source('Scripts/01_preprocessing_FMM_component_analysis_internal_boot-2.R')
source("../GSECA/Scripts/config.R")

# paths ---
path_results <- dirname(path_test_comp_boot)

if(!dir.exists(path_results)) dir.create(path_results, recursive = T)

# parameters ---
NCORES = 2
nboot  = gsub(".*_boot(\\d+).rds","\\1",path_test_comp_boot)

# 1. ANALYSIS OF RESULTS and SELECTION ----
data_list <- readRDS(path_test_comp_boot)

DF = rbind.data.frame()

for (data in data_list){
  df_means   = ldply(data$mu, function(c){rbind(c)})
  df_sds     = ldply(data$sd, function(c){rbind(c)})
  df_lambdas = ldply(data$lambda, function(c){rbind(c)})
  
  df= cbind(data[, c('BIC','sampleID', 'n_comp', 'boot')], df_means, df_sds, df_lambdas)
  
  DF = rbind.data.frame(DF, df)
  
} 

colnames(DF)[5:10] = c('m1', 'm2',
                       's1', 's2',
                       'l1', 'l2')

# 2. parameters for fit filtering ----
DF$th1 = DF$m1+DF$s1
DF$pass_fit2 = ifelse(DF$n_comp == 2 & DF$th1<DF$m2 & DF$l1 > 0.1 & DF$l2 > 0.1, T, F )
DF$selection = T
DF[which(DF$pass_fit2==F & DF$n_comp==2), 'selection'] <- F

saveRDS(DF, file = paste0(path_results,"/DF_allParameters_boot",nboot,".rds"))

# 3. Select best model based on BIC value ----
res_BIC = subset(DF, selection == T) %>% group_by(boot, sampleID)  %>% dplyr::slice_min(BIC)
res_BIC = as.data.frame(res_BIC)
res_BIC = res_BIC %>% group_by(sampleID) %>% mutate(mfs_model=names(which.max(table(n_comp))))
selection = res_BIC %>% group_by(sampleID) %>% dplyr::slice(1)

saveRDS(selection, file = paste0(path_results,"/ParameterSuggestions_boot",nboot,".rds"))

setwd('/scratchnet/cgb/SC/')

#LIBRARIES ===========================
library(Matrix)
library(dplyr)

#CONFIGS ==========================
#source("Scripts/generics.R")
source("/hpcnfs/data/cgb/GSECA/Scripts/config.R")
names_to_column = function(mylist) mapply(function(x,y){ x$sampleID=y; return(x)}, mylist, names(mylist), SIMPLIFY = F)

# LOADING DATASET ====================


arguments=commandArgs(trailingOnly = TRUE)

filename = arguments[1]

data=readRDS(file = paste0("Data/",filename))

data = data[, ! names(data) == 'ensembl_gene_id' ]

data[data<1] = 0
 
m = Matrix( as.matrix(data), sparse = T)


OUTDIR = arguments[3]


#01_EM ====================================
#__EVALUATION COMPOMENTES =================

source('Scripts/01_preprocessing_FMM_component_analysis_internal_boot.R')

NCORES = arguments[2]

nboot = arguments[4]

# bootstrapping 

for(i in 1:nboot){


  print(i)

  mm.gwc =  cbind.data.frame(type='GWC', mixture_information_criteria_for_eval(m, nc = NCORES))

  mm.gwc$boot=i


  saveRDS(mm.gwc, file=paste0(OUTDIR,"/test_comp_boot_",i,"_", filename))

}

#02_SELECTION ====================================
#__ANALYSIS OF RESULTS and SELECTION =============


f  <- list.files(path=OUTDIR,
                 recursive=F,
                 pattern="comp_boot",
                 full.names=T)


DF = rbind.data.frame()

for (i in f){
  data=readRDS(i) 
  df_means   = ldply(data$mu, function(c){rbind(c)})
  df_sds     = ldply(data$sd, function(c){rbind(c)})
  df_lambdas = ldply(data$lambda, function(c){rbind(c)})
  
  df= cbind(data[, c('BIC','sampleID', 'n_comp', 'boot')], df_means, df_sds, df_lambdas)
  
  DF = rbind.data.frame(DF, df)
  
} 

colnames(DF)[5:10] = c('m1', 'm2',# 'm3',
                       's1', 's2',# 's3',
                       'l1', 'l2')#, 'l3')


#parameters for fit filtering 

DF$th1 = DF$m1+DF$s1
#DF$th4 = DF$m3-DF$s3

DF$pass_fit2 = ifelse(DF$n_comp == 2 & DF$th1<DF$m2 & DF$l1 > 0.1 & DF$l2 > 0.1, T, F )
#DF$pass_fit3 = ifelse(DF$n_comp == 3 & DF$th1<DF$m2 & DF$m2<DF$th4 &  DF$l1 > 0.1 & DF$l2 > 0.1 & DF$l3 > 0.1, T, F)

DF$selection = T

DF[which(DF$pass_fit2==F & DF$n_comp==2), 'selection'] <- F
#DF[which(DF$pass_fit3==F & DF$n_comp==3), 'selection'] <- F


saveRDS(DF, file = paste0(OUTDIR,"/DF_allParameters_boot",nboot,"_",filename))

#select best model based on BIC value 


res_BIC = subset(DF, selection == T) %>% dplyr::group_by(boot, sampleID)  %>% dplyr::slice_min(BIC)

res_BIC = as.data.frame(res_BIC)

res_BIC = res_BIC %>% dplyr::group_by(sampleID) %>% dplyr::mutate(mfs_model=names(which.max(table(n_comp))))

selection = res_BIC %>% dplyr::group_by(sampleID) %>% dplyr::slice(1)

saveRDS(selection, file = paste0(OUTDIR,"/ParameterSuggestions_boot",nboot,"_",filename))





  
  













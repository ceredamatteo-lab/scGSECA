# GMM component analysis for preprocessing 

# 0.0 Resources ====
# Libraries
library(MASS)
library(mixtools)
library(ggplot2)
library(Matrix)
library(broom)
library(hexbin)
library(gridExtra)
library(ggplot2)
library(ggpubr)
library(ggsci)
library(plyr)
library(parallel)
library(reshape2)
library(RColorBrewer)
library(circlize)
library(dplyr)


# 0.1 UTILS ----------

source("~/scGSECA/Scripts/scGSECA_general_config.R")

names_to_column = function(mylist) {mapply(function(x,y){ x$sampleID=y; return(x)}, mylist, names(mylist), SIMPLIFY = F)}


# 1.0 Functions for metrics ===========
mix_AIC = function ( mixM, mixture = T ) {
  # This function applies Akaike's information criterion 
  # to objects of class "mixEM"
  # AICc corrected AIC
  loglikelihood = mixM$loglik
  if(!mixture){
    K=2
  } else{
    K = length(mixM$mu) + length(mixM$sigma) + length(mixM$lambda)-1
  }
  aic = 2*K*length(mixM$x)/(length(mixM$x)-K-1) - 2*loglikelihood
  return(aic)
}

mix_BIC = function ( mixM, mixture = T ) {
  # This function applies Schwarz's Bayesian criterion to objects of class "mixEM"
  loglikelihood = mixM$loglik
  if(!mixture){
    bic = 2*log(length(mixM$n)) - 2*loglikelihood
  } else {
    K = length(mixM$mu) + length(mixM$sigma) + length(mixM$lambda)-1
    bic = K*log(length(mixM$x)) - 2*loglikelihood
  }
  return (bic)
}

# 2.0 Functions for GMM ===========

GMM_1 = function(x){
  x  = subset(x, !is.na(log_value) & is.finite(log_value) )
  
  loop = 0
  normMix = NA
  while(loop <= 15){
    normMix = fitdistr(na.omit(x$log_value), "normal")
    loop = loop +1
  }
  
  x$AIC = mix_AIC(normMix, mixture = F)
  x$BIC = mix_BIC(normMix, mixture = F)
  x$LogLik = normMix$loglik
  x$n_comp=1
  
  x$mu = normMix$estimate[1]
  x$sd = normMix$estimate[2]
  x$lambda = 1
  
  return(unique(x[, grep('AIC|BIC|LogLik|n_comp|mu|sd|lambda', colnames(x))]))
  
}

GMM_2 = function(x
                 , iterations = 500 # max number of iterations to reach correct results
                 , nm_k = 2
                 , nm_fast = TRUE
                 , nm_maxit = 10000
                 , nm_epsilon =  0.001){
  
  x  = subset(x, !is.na(log_value) & is.finite(log_value) )
  
  normMix     = NA
  infloop     = 0
  threshold_1 = 1
  threshold_2 = 0
  lambda1 = 0.05
  lambda2 = 0.001
  
  while( (threshold_1>threshold_2) | ( lambda2 < 0.1 ) | ( lambda1 < 0.1 )) {
    
    normMix = tryCatch(normalmixEM(  x$log_value
                                     , k       = nm_k
                                     , fast    = nm_fast
                                     , maxit   = nm_maxit
                                     , epsilon = nm_epsilon
                                     , verb = F
                                     , arbmean = T
    ), error=function(e) print('failed'))
    
    
    
    if(normMix!='failed'){
      mean_1 <- min(normMix$mu)
      mean_2 <- max(normMix$mu)
      lambda1 <- normMix$lambda[which.min(normMix$mu)]
      lambda2 <- normMix$lambda[which.max(normMix$mu)]
      st1     <- normMix$sigma[which.min(normMix$mu)]
      st2     <- normMix$sigma[which.max(normMix$mu)]
      threshold_1 <- mean_1 + normMix$sigma[which.min(normMix$mu)]
      threshold_2 <- mean_2 #- normMix$sigma[which.max(normMix$mu)]
      
      x$AIC = mix_AIC(normMix)
      x$BIC = mix_BIC(normMix)
      x$LogLik = normMix$loglik
      
      cat( 't1:\t',threshold_1 ,'t2:\t',threshold_2
           ,'m1:\t' ,mean_1 ,'m2:\t',mean_2
           ,'s1:\t' ,st1 ,'s2:\t',st2
           ,'l1:\t' ,lambda1 ,'l2:\t',lambda2
           ,'infloop:\t',infloop,'\n')
      
    }
    
    infloop=infloop+1 # to avoid infinite loops
    if(infloop > iterations){
      #break
      stop('no passing filter GMM')
    }
  }
  x$AIC = mix_AIC(normMix, mixture = T)
  x$BIC = mix_BIC(normMix, mixture = T)
  x$LogLik = normMix$loglik
  x$n_comp = 2
  
  
  ordering=order(normMix$mu)
  x$mu = list(normMix$mu[ordering])
  x$sd = list(normMix$sigma[ordering])
  x$lambda = list(normMix$lambda[ordering])
  
  return(unique(x[, grep('AIC|BIC|LogLik|n_comp|mu|sd|lambda', colnames(x))]))
}


mixture_information_criteria_for_eval = function(data, 
                                               normalization = "TPM", 
                                               nc=2, 
                                               set.cores = "manual", 
                                               ne_value=0.01 ){

  lm = lapply_pb(seq_len(ncol(data)), function(i) cbind.data.frame('geneID' = rownames(data)
                                                                   ,'log_value' = log2(data[,i])))
  lm = lapply(lm, unrowname)
  names(lm) = colnames(data)
  
  gc(verbose = F)
  
  message(paste0("[*] Get Mixtures up to 2 components ===="))
  # nclust = ncl
  # print(nclust)
  if(set.cores == "auto"){
    ncor <- detectCores()
    message(paste0("-- Parallelizing, ",ncor," cores detected ... "))
  } else if (set.cores == "manual") {
    ncor <- nc
    message(paste0("-- Parallelizing, ",ncor," cores ... "))
  }
  
  
  GMM_1_trycatch = function(x){
    tryCatch(GMM_1(x), error = function(x) return(NA))
  } 
  
  GMM_2_trycatch = function(x, nm_k ){
    tryCatch(GMM_2(x, nm_k = 2), error = function(x) return(NA))
  } 
  
  
  s = list()
  message("[*] GMM 1 component ...")
  s[[1]] = mclapply(lm, GMM_1_trycatch, mc.cores = ncor, mc.silent = T)
  
  
  message("[*] GMM 2 component ...")
  s[[2]] = mclapply(lm, GMM_2_trycatch, mc.cores = ncor, mc.silent = T)
  
  
  s = lapply(s, function(el){
    na = which(sapply(el, length)!=7);
    if(length(na)>0) el=el[-na];
    el = names_to_column(el)
    el = do.call(rbind.data.frame, el)
    # el = melt(el, id.vars = c('sampleID', 'n_comp'))
    return(el)
  })
  
  df  = do.call(rbind.data.frame, s)
  return(df)
}


# 3.0 Function for preprocessing ===========



preprocessingModelSelection = function(filename, #matrix should be genes X cells ("ensembl_gene_id" column is allowed)
                                       OUTDIR, 
                                       NCORES, 
                                       nboot
                                       ){
  
  folder = strsplit(filename, '.rds')[[1]]
  
  data = readRDS(file = paste0(OUTDIR,filename))
  
  data = data[, ! names(data) == 'ensembl_gene_id' ]
  
  data[data<1] = 0 #filter on tpm counts 
  
  m = Matrix( as.matrix(data), sparse = T)
  
  dir.create(paste0(OUTDIR,"/", folder))
  
  
  # bootstrapping 
  
  for(i in 1:nboot){
    
    
    print(i)
    
    mm.gwc =  cbind.data.frame(type='GWC', mixture_information_criteria_for_eval(m, nc = NCORES))
    
    mm.gwc$boot=i
    
    
    saveRDS(mm.gwc, file=paste0(OUTDIR,"/", folder, "/test_comp_boot_",i,"_", filename))
    
  }
  
  #02_SELECTION 
  #__ANALYSIS OF RESULTS and SELECTION 
  
  f  <- list.files(path=paste0(OUTDIR, "/", folder),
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
  
  colnames(DF)[5:10] = c('m1', 'm2',
                         's1', 's2',
                         'l1', 'l2')
  
  
  #parameters for fit filtering 
  
  DF$th1 = DF$m1+DF$s1
  
  
  DF$pass_fit2 = ifelse(DF$n_comp == 2 & DF$th1<DF$m2 & DF$l1 > 0.1 & DF$l2 > 0.1, T, F )
  
  DF$selection = T
  
  DF[which(DF$pass_fit2==F & DF$n_comp==2), 'selection'] <- F
  
  saveRDS(DF, file = paste0(OUTDIR, "/", folder,"/DF_allParameters_boot",nboot,"_",filename))
  
  #select best model based on BIC value 
  
  
  res_BIC = subset(DF, selection == T) %>% dplyr::group_by(boot, sampleID)  %>% dplyr::slice_min(BIC)
  
  res_BIC = as.data.frame(res_BIC)
  
  res_BIC = res_BIC %>% dplyr::group_by(sampleID) %>% dplyr::mutate(mfs_model=names(which.max(table(n_comp))))
  
  selection = res_BIC %>% dplyr::group_by(sampleID) %>% dplyr::slice_min(BIC) #select fit with the best BIC
  
  saveRDS(selection, file = paste0(OUTDIR, "/", folder,"/ParameterSuggestions_boot",nboot,"_",filename))

  }







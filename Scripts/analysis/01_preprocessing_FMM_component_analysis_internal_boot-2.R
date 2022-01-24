# GMM component analysis

# source("~/Desktop/glioblastoma/R_Scripts/GBM-develop/Scripts/config/generics.R")
# source("~/Desktop/PHD/SC_projects/scGSECA/Scripts/generics.R")

# 0. Resources ====
# Libraries
library(MASS)
library(mixtools)
library(plyr)
library(parallel)
library(reshape2)
library(ggplot2)
library(RColorBrewer)

 
# Functions 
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

GMM_1 = function(x){
  # x  = subset(x, !is.na(log_value) & is.finite(log_value) )
  # x  = subset(x, !is.na(log_value) & is.finite(log_value) & log_value>=1)
  x  = subset(x, !is.na(log_value) & is.finite(log_value) & log_value>0)
  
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
  
  # return(unique(x[,-which(colnames(x) %in% c("symbol", "value", "log_value"))]))
  # return(normMix)
  return(unique(x[, grep('AIC|BIC|LogLik|n_comp|mu|sd|lambda', colnames(x))]))
  
}

GMM_2 = function(x
              , iterations = 10 # max number of iterations to reach correct results
              , nm_k = 2
              , nm_fast = TRUE
              , nm_maxit = 10000
              , nm_epsilon =  0.001){

  # x  = subset(x, !is.na(log_value) & is.finite(log_value) )
  # x  = subset(x, !is.na(log_value) & is.finite(log_value) & log_value>=1)
  x  = subset(x, !is.na(log_value) & is.finite(log_value) & log_value>0)
  
  normMix     = NA
  infloop     = 0
  threshold_1 = 1
  threshold_2 = 0
  lambda1 = 0.05
  lambda2 = 0.001

  while( (threshold_1>threshold_2) | (lambda1 < 0.1) | (lambda2 < lambda1)) {
    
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
    threshold_2 <- mean_2 - normMix$sigma[which.max(normMix$mu)]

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


GMM_3 = function(x
                 , iterations = 10 # max number of iterations to reach correct results
                 , nm_k = 3
                 , nm_fast = TRUE
                 , nm_maxit = 10000
                 , nm_epsilon =  0.001){
  
  x  = subset(x, !is.na(log_value) & is.finite(log_value) )
  
  normMix     = NA
  infloop     = 0
  threshold_1 = 1
  threshold_2 = 0
  threshold_3 = 3
  threshold_4 = 2
  
  lambda1 = 0.05
  lambda2 = 0.001
  lambda3 = 0.001
  
  while( (threshold_1>threshold_2) | (threshold_3>threshold_4) | (lambda1 < 0.1) | (lambda2 < lambda1) | (lambda3 < lambda2)) {
    
    normMix = tryCatch(normalmixEM(  x$log_value
                                     , k       = nm_k
                                     , fast    = nm_fast
                                     , maxit   = nm_maxit
                                     , epsilon = nm_epsilon
                                     , verb = F
                                     , arbmean = T
    ), error=function(e) print('failed'))
    
    
    
    if(normMix!='failed'){
      
      ordering=order(normMix$mu)
      normMix$mu     = normMix$mu[ordering]
      normMix$sigma  = normMix$sigma[ordering]
      normMix$lambda = normMix$lambda[ordering]
      
      mean_1 <- normMix$mu[1]
      mean_2 <- normMix$mu[2]
      mean_3 <- normMix$mu[3]
      
      lambda1 <- normMix$lambda[1]
      lambda2 <- normMix$lambda[2]
      lambda3 <- normMix$lambda[3]
      
      st1     <- normMix$sigma[1]
      st2     <- normMix$sigma[2]
      st3     <- normMix$sigma[3]
      
      threshold_1 <- mean_1 + st1
      threshold_2 <- mean_2 - st2
      threshold_3 <- mean_2 + st2
      threshold_4 <- mean_3 - st3
      
      
      x$AIC = mix_AIC(normMix)
      x$BIC = mix_BIC(normMix)
      x$LogLik = normMix$loglik
      
      # cat( 't1:\t',threshold_1 ,'t2:\t',threshold_2
      #      ,'m1:\t' ,mean_1 ,'m2:\t',mean_2
      #      ,'s1:\t' ,st1 ,'s2:\t',st2
      #      ,'l1:\t' ,lambda1 ,'l2:\t',lambda2
      #      ,'infloop:\t',infloop,'\n')
      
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
  x$n_comp = 3
  
  x$mu = list(normMix$mu)
  x$sd = list(normMix$sigma)
  x$lambda = list(normMix$lambda)
  
  return(unique(x[, grep('AIC|BIC|LogLik|n_comp|mu|sd|lambda', colnames(x))]))
}



mixture_information_criteria_for_eval=function(data, 
                                               normalization = "TPM", 
                                               nc=2, 
                                               set.cores = "manual", 
                                               ne_value=0.01 ){
                                             #  g.max=6){
  # Apply mixture models with increasing number of components 
  # and compute AIC and BIC for each model
  
  # data$log_value=NA
  # data$log_value[which(data$value>ne_value)]=log2(data$value[which(data$value>ne_value)])                               
  # rna=data[,c("geneID","sampleID", "log_value")]
  # l=dlply(rna, ~sampleID)
  # rm(data, rna)-
  lm = lapply_pb(seq_len(ncol(data)), function(i) {
    if(grepl("log",normalization,ignore.case = T)) {
      cbind.data.frame('geneID' = rownames(data), 'log_value'=data[,i])  
      # data[,i]
   } else {
     cbind.data.frame('geneID' = rownames(data), 'log_value'=log2(data[,i]))
     # log2(data[,i])
   }})
  lm = lapply(lm, unrowname)
  names(lm) = colnames(data)
  
  gc(verbose = F)
  
  # message(paste0("[*] Get Mixtures up to 3 components ===="))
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
  
  # GMM_3_trycatch = function(x, nm_k ){
  #   tryCatch(GMM_3(x, nm_k = 3), error = function(x) return(NA))
  # } 
  
  s = list()
  message("[*] GMM 1 component ...")
  s[[1]] = mclapply(lm, GMM_1_trycatch, mc.cores = ncor, mc.silent = T)
  
  
  message("[*] GMM 2 component ...")
  s[[2]] = mclapply(lm, GMM_2_trycatch, mc.cores = ncor, mc.silent = T)
  
  # message("[*] GMM 3 component ...")
  # s[[3]] = mclapply(lm, GMM_3_trycatch, mc.cores = ncor, mc.silent = T)
  
  
  
  # for(i in 2:g.max){
  #   message("[*] GMM ",i," components ...")  
  #   s[[i]] = mclapply(lm, GMM_N_trycatch, nm_k=i , mc.cores = ncor, mc.silent = T)
  # }
  
  
  s = lapply(s, function(el){
    na = which(sapply(el, length)!=7);
    if(length(na)>0) el=el[-na];
    el = names_to_column(el)
    el = do.call(rbind.data.frame, el)
    # el = melt(el, id.vars = c('sampleID', 'n_comp'))
    return(el)
  })
  
  df  = do.call(rbind.data.frame, s)
  # df$n_comp = factor(df$n_comp, levels=as.character(1:g.max))
  return(df)
  }

names_to_column = function(mylist) mapply(function(x,y){ x$sampleID=y; return(x)}, mylist, names(mylist), SIMPLIFY = F)
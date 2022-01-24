# MIXTURE MODEL =============
# Functions to fit a two-component Gaussian Mixture model to gene expression
# distributions and define the expression classes.

GMM_posterior_bimodals <- function(x
                                   , my_perc  = y  # quantiles of expression distribution to start with as.numeric(sug4[,c('m1','m2','m3')])
                                   , iterations = 100 # max number of iterations to reach correct results
                                   , nm_k = 2
                                   , nm_fast = TRUE
                                   , nm_maxit = 10000
                                   , nm_epsilon =  0.001
){
  
  my_perc <- my_perc[c('m1', 'm2')]
  # x <- data.frame("log_value" = x)
  na <- subset(x, is.na(log_value) | !is.finite(log_value) )
  x  <- subset(x, !is.na(log_value) & is.finite(log_value) )
  
  #perc = quantile(x$log_value, seq(0,1,.05))[ my_perc ]
  
  #initialization of internal variables
  normMix     = NA
  infloop     = 0
  threshold_1 = 1
  threshold_2 = 0
  #threshold_3 = 0
  mean_1      = 5
  mean_2      = 10
  #mean_3      = 20
  lambda1 = 0
  lambda2 = 0
  #lambda3 = 0 
  st1 = 1
  st2 = 0
  #st3 = 0
  
  set.seed(51294)
  
  while( (threshold_1>threshold_2) | ( lambda2 < 0.1 ) | ( lambda1 < 0.1 ) ) {
    #set.seed(30580)
    normMix <- normalmixEM(  x$log_value
                             , mu      = as.numeric(my_perc)
                             , k       = nm_k
                             , fast    = nm_fast
                             , maxit   = nm_maxit
                             , epsilon = nm_epsilon
    )
    normMix$Mu <- unlist(normMix$mu)
    
    OR = order(as.numeric(normMix$Mu))
    normMix$Mu = normMix$Mu[OR]
    mean_1 <- normMix$Mu[1]
    mean_2 <- normMix$Mu[2]
    #mean_3 <- normMix$Mu[3]
    
    normMix$lambda = normMix$lambda[OR]
    lambda1 <- normMix$lambda[1]
    lambda2 <- normMix$lambda[2]
    #lambda3 <- normMix$lambda[3]
    
    normMix$sigma = normMix$sigma[OR]
    st1     <- normMix$sigma[1]
    st2     <- normMix$sigma[2]
    #st3     <- normMix$sigma[3]
    
    normMix$posterior = normMix$posterior[, OR]
    colnames(normMix$posterior) <- c('comp.1', 'comp.2')
    
    threshold_1 <- as.numeric(mean_1) + as.numeric(st2)
    threshold_2 <- mean_2
    #threshold_3 <- as.numeric(mean_3) - as.numeric(st3)
    
    infloop=infloop+1 # to avoid infinite loops
    
    cat( 't1:\t',threshold_1 ,'t2:\t',threshold_2
         ,'m1:\t' ,mean_1 ,'m2:\t',mean_2 
         ,'s1:\t' ,st1 ,'s2:\t',st2 ,'s3:\t'
         ,'l1:\t' ,lambda1 ,'l2:\t',lambda2 
         ,'infloop:\t',infloop,'\n')
    
    if(infloop > iterations){
      break
    }
  }
  
  na$comp.1 <- NA
  na$comp.2 <- NA
  #na$comp.3 <- NA
  x$comp.1  <- normMix$posterior[,1]
  x$comp.2  <- normMix$posterior[,2]
  #x$comp.3  <- normMix$posterior[,3]
  
  x <- as.data.frame(rbind(x,na))
  x <- unrowname(x)
  
  x$mean1   <- normMix$Mu[1]
  x$mean2   <- normMix$Mu[2]
  #x$mean3   <- normMix$Mu[3]
  x$st1     <- normMix$sigma[1]
  x$st2     <- normMix$sigma[2]
  #x$st3     <- normMix$sigma[3]
  x$lambda1 <- normMix$lambda[1]
  x$lambda2 <- normMix$lambda[2]
  #x$lambda3 <- normMix$lambda[3]
  
  return(x)
}



assignToComp2 <- function(x, ne=T, posterior_cutoff=.8)
{
  
  # The function assign genes to one of the two
  # components of the FMM, using the posterior
  # probabilities of the model
  message(paste0("posterior_cutoff = ", posterior_cutoff))
  x$expr_class = 'ME'
  
  if(ne) {
    i.na = which(is.na(x$log_value))
    if(length(i.na)>0) x$expr_class [ i.na ] = "NE"
  }
  
  x$expr_class [ which(x$comp.1>=posterior_cutoff) ] = 'LE'
  x$expr_class [ which(x$comp.2>=posterior_cutoff) ] = 'HE'
  
  x$expr_class [ which(x$log_value < x$mean1) ] = 'LE'
  x$expr_class [ which(x$log_value > x$mean2) ] = 'HE'
  
  return(x)
}



set_expression_class_on_posterior2 <- function(x
                                               , posterior_cutoff=.8
                                               , nClass='Class7_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass7_bimodals <- function(x, ...)
{
  # Define 7 expression classes
  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp2(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value)
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["25%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["25%"] & x$log_value<=qt["50%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["50%"] & x$log_value<=qt["75%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>=qt["75%"] ) ] = 'HE4'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE1','HE2','HE3','HE4'))
  
  return(x)
}


get_mixture_expr_class_bimodals <- function(rna
                                            , sugg.list #+++++++++++++
                                            , ne_value=0.0
                                            , nClass='Class7_bimodals'
                                            , ncor=2){
  
  message(" === FMM and DD === \n",
          "[*] NE threshold: "                , ne_value, "\n",
          "[*] Number of Expression Classes: ", nClass  , "\n",
          " -- Parallelizing "                , ncor    , " cores ...")
  
  samples <- unique(rna[ ,c("SampleID", "type")])
  samples <- unrowname(samples)
  rna <- rna[ ,c("SampleID", "geneID", "value")]
  
  rna$log_value <- NA
  rna$log_value[which(rna$value>ne_value)] <- log2(rna$value[which(rna$value>ne_value)])
  
  message("[*] FMM Getting thresholds ...")
  
  l <- dlply(rna[,c("SampleID","geneID", "log_value")], ~SampleID,
             function(x) x[,c("geneID","log_value")])
  
  if(.Platform$OS.type=="unix"){
    # on unix-like architectures
    l <- mcmapply(function(x,y){ #++++++++++++++
      tryCatch(GMM_posterior_bimodals(x,y), error = function(x) return(NA))
    }
    , mc.silent = T, mc.cores = ncor, x=l, y=sugg.list, SIMPLIFY = F
    )
  } else {
    # on other OS, e.g. Windows
    sfInit(parallel=TRUE, cpus=ncor, type="SOCK")
    sfLibrary(mixtools)
    sfLibrary(plyr)
    sfExport(list = c('GMM_posterior'))
    sfClusterSetupRNG()
    l <- sfLapply(l, function(x){
      tryCatch(GMM_posterior_bimodals(x), error = function(x) return(NA))
    }
    )
    sfStop()
  }
  
  n_na <-  length(which(is.na(l)))
  if ( n_na != 0 ) {
    warning(paste0(" -- Excluding ", n_na," samples not fitted by the mixture"))
    nm <- names(which(is.na(l)))
    print(paste0("-- Excluded sample: ",nm))
    l[which(is.na(l))] <- NULL
    samples <- samples[!samples[, "SampleID"]%in%nm, ]
  }
  
  stats <- lapply(l, function(x) x[1,c('mean1','mean2','st1','st2','lambda1','lambda2')])
  stats <- do.call(rbind,stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID),])
  stats <- unrowname(stats)
  
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[,!colnames(x)%in%c('st1','st2', 'lambda1','lambda2')]) #++++++++'mean1','mean2', 'mean3',
  l <- suppressMessages(lapply_pb(l, set_expression_class_on_posterior2, posterior_cutoff=.8, nClass=nClass))
  
  # rna <- do.call("rbind", l)
  
  return(list( 'expr_class'=l
               ,'mixture_model'=stats))
}


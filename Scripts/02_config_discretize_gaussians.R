#different discretizations for bimodals 

source('~/Desktop/PHD/SC_projects/scGSECA/Scripts/noNE_scGSECA_gaussian.R')

#2 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_2classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class2_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

setExpressionClass2_gaussian <- function(x, ...)
{
  # Define 2 expression classes
  message(" -- # 2 classes (NE, E)")
  x <- assignToComp1(x, ne=T, ...)
  
  x$expr_class [ which(x$expr_class!='NE' ) ] = 'E'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','E'))
  
  return(x)
}



#3 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_3classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class3_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass3_gaussian <- function(x, ...)
{
  # Define 3 expression classes
  message(" -- # 3 classes (NE, LE, HE)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value)
  
  x$expr_class [which(x$expr_class=='ME' & x$log_value<=qt["50%"]) ] = 'LE'
  x$expr_class [which(x$expr_class=='ME'& x$log_value>qt["50%"])] = 'HE'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','HE'))
  
  return(x)
}

#4 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_4classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class4_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass4_gaussian <- function(x, ...)
{
  # Define 4 expression classes
  message(" -- # 4 classes (NE, LE, ME, HE)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value,seq(0,1,0.33))
  
  x$expr_class [which(x$expr_class=='ME' & x$log_value<=qt["33%"]) ] = 'LE'
  x$expr_class [which(x$expr_class=='ME' & x$log_value>qt["66%"])] = 'HE'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE'))
  
  return(x)
}

#5 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_5classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class5_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass5_gaussian <- function(x, ...)
{
  # Define 5 expression classes
  message(" -- # 5 classes (NE, LE, ME, HE1, HE2)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value)
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value<=qt["25%"]) ] = 'LE'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["50%"] & x$log_value<=qt["75%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='ME'& x$log_value>qt["75%"]) ] = 'HE2'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE', 'ME','HE1', 'HE2'))
  
  return(x)
}


#6 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_6classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class6_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass6_gaussian <- function(x, ...)
{
  # Define 6 expression classes
  message(" -- # 6 classes (NE, LE, ME, HE1, HE2, HE3)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value, seq(0,1,0.2))
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value<=qt["20%"]) ] = 'LE'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["40%"] & x$log_value<=qt["60%"]) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["60%"] & x$log_value<=qt["80%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["80%"] ) ] = 'HE3'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE', 'ME','HE1', 'HE2', 'HE3'))
  
  return(x)
}


#7 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_7classes <- function(x
                                               , posterior_cutoff=.9
                                               , nClass='Class7_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass7_gaussian <- function(x, ...)
{
  # Define 7 expression classes
  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value, seq(0, 1, 0.16) )
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["0%"] & x$log_value<=qt["16%"]) ] = 'LE'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["16%"] & x$log_value<=qt["32%"]) ] = 'ME'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["32%"] & x$log_value<=qt["48%"]) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["48%"] & x$log_value<=qt["64%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["64%"] & x$log_value<=qt["80%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["80%"])] = 'HE4'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE1','HE2','HE3','HE4'))
  
  return(x)
}

#8 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_8classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class8_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass8_gaussian <- function(x, ...)
{
  # Define 8 expression classes
  message(" -- # 8 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value, seq(0, 1, 0.14) )
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["0%"] & x$log_value<=qt["14%"]) ] = 'LE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["14%"] & x$log_value<=qt["28%"]) ] = 'LE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["42%"] & x$log_value<=qt["56%"]) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["56%"] & x$log_value<=qt["70%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["70%"] & x$log_value<=qt["84%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["84%"])] = 'HE4'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2','ME','HE1','HE2','HE3','HE4'))
  
  return(x)
}


#9 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_9classes <- function(x
                                                                , posterior_cutoff=.9
                                                                , nClass='Class9_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass9_gaussian <- function(x, ...)
{
  # Define 9 expression classes
  message(" -- # 9 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value, seq(0, 1, 0.125) )
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["0%"] & x$log_value<=qt["12.5%"]) ] = 'LE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["12.5%"] & x$log_value<=qt["25%"]) ] = 'LE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["37.5%"] & x$log_value<=qt["50%"]) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["50%"] & x$log_value<=qt["62.5%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["62.5%"] & x$log_value<=qt["75%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["75%"] & x$log_value<=qt["87.5%"]) ] = 'HE4'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["87.5%"])] = 'HE5'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2','ME','HE1','HE2','HE3','HE4', "HE5"))
  
  return(x)
}


#10 CLASSI ================================================================
set_expression_class_on_posterior_gaussian_10classes <- function(x
                                                                , posterior_cutoff=.9
                                                                , nClass='Class10_gaussian')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass10_gaussian <- function(x, ...)
{
  # Define 10 expression classes
  message(" -- # 10 classes (NE, LE1, LE2, LE3, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp1(x, ne=T, ...)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value, seq(0, 1, 0.11) )
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["0%"] & x$log_value<=qt["11%"]) ] = 'LE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["11%"] & x$log_value<=qt["22%"]) ] = 'LE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["22%"] & x$log_value<=qt["33%"]) ] = 'LE3'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["44%"] & x$log_value<=qt["55%"]) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["55%"] & x$log_value<=qt["66%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["66%"] & x$log_value<=qt["77%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["77%"] & x$log_value<=qt["88%"]) ] = 'HE4'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["88%"])] = 'HE5'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2', 'LE3','ME','HE1','HE2','HE3','HE4', "HE5"))
  
  return(x)
}













get_mixture_expr_class_gaussian <- function(rna
                                            , ne_value=0.0
                                            , NCLASS =2
                                            , ncor=2
                                            , posterior.cutoff = 0.9){
  
  
  nClass = paste0('Class', NCLASS, '_gaussian')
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
    l <- mcmapply(function(x){ #++++++++++++++,y
      tryCatch(GMM_posterior_gaussian(x), error = function(x) return(NA))
    }
    , mc.silent = T, mc.cores = ncor, x=l, SIMPLIFY = F
    )
  } else {
    # on other OS, e.g. Windows
    sfInit(parallel=TRUE, cpus=ncor, type="SOCK")
    sfLibrary(mixtools)
    sfLibrary(plyr)
    sfExport(list = c('GMM_posterior'))
    sfClusterSetupRNG()
    l <- sfLapply(l, function(x){
      tryCatch(GMM_posterior_gaussian(x), error = function(x) return(NA))
    }
    )
    sfStop()
  }
  
  n_na <-  length(which(is.na(l)))
  if ( n_na != 0 ) {
    warning(paste0(" -- Excluding ", n_na," samples not fitted by the mixture"))
    nm <- names(which(is.na(l)))
    l[which(is.na(l))] <- NULL
    samples <- samples[!samples[, "SampleID"]%in%nm, ]
  }
  
  stats <- lapply(l, function(x) x[1,c('mean1','st1','lambda1')])
  stats <- do.call(rbind,stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID),])
  stats <- unrowname(stats)
  
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[,!colnames(x)%in%c('st1','st2', 'lambda1','lambda2')]) #++++++++'mean1','mean2', 'mean3',
  function_to_apply = get(paste0('set_expression_class_on_posterior_gaussian_', NCLASS , 'classes'))
  l <- suppressMessages(lapply_pb(l, function_to_apply, posterior_cutoff=posterior.cutoff, nClass=nClass))   #MODIFICA IN BASE AL N CLASSI
  
  # rna <- do.call("rbind", l)
  
  return(list( 'expr_class'=l
               ,'mixture_model'=stats))
}

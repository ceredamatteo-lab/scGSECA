#different discretizations for bimodals 

source('Scripts/noNE_scGSECA_bimodals.R')

#2 CLASSI ================================================================
set_expression_class_on_posterior2classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class2_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass2_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 2 expression classes
  message(" -- # 2 classes (NE, E)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  
  x$expr_class [ which(x$expr_class!='NE' ) ] = 'E'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','E'))
  
  return(x)
}


#3 CLASSI ================================================================
set_expression_class_on_posterior3classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class3_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass3_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 3 expression classes
  message(" -- # 3 classes (NE, LE, HE)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='ME')$log_value)
  
  x$expr_class [ which(x$expr_class=='ME' & x$log_value<=qt["50%"] ) ] = 'LE'
  x$expr_class [ which(x$expr_class=='ME' & x$log_value>qt["50%"] ) ] = 'HE'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','HE'))
  
  return(x)
}

#4 CLASSI ================================================================
set_expression_class_on_posterior4classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class4_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass4_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 4 expression classes
  message(" -- # 4 classes (NE, LE, ME, HE)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE'))
  
  return(x)
}

#5 CLASSI ================================================================
set_expression_class_on_posterior5classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class5_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass5_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 5 expression classes
  message(" -- # 5 classes (NE, LE, ME, HE1, HE2)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value)
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["50%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["50%"]) ] = 'HE2'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE', 'ME','HE1', 'HE2'))
  
  return(x)
}


#6 CLASSI ================================================================
set_expression_class_on_posterior6classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class6_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass6_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 6 expression classes
  message(" -- # 6 classes (NE, LE, ME, HE1, HE2, HE3)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value, seq(0,1,0.33))
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["33%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["33%"] & x$log_value<=qt["66%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["66%"]) ] = 'HE3'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE', 'ME','HE1', 'HE2', 'HE3'))
  
  return(x)
}


#7 CLASSI ================================================================
set_expression_class_on_posterior7classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class7_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass7_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 7 expression classes
  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value)
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["25%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["25%"] & x$log_value<=qt["50%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["50%"] & x$log_value<=qt["75%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["75%"] ) ] = 'HE4'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE','ME','HE1','HE2','HE3','HE4'))
  
  return(x)
}


#8 CLASSI ================================================================
set_expression_class_on_posterior8classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class8_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass8_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 8 expression classes
  message(" -- # 8 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value)
  qtl = quantile(subset(x, expr_class=='LE')$log_value)
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["25%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["25%"] & x$log_value<=qt["50%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["50%"] & x$log_value<=qt["75%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["75%"] ) ] = 'HE4'
  
  x$expr_class [ which(x$expr_class=='LE' & x$log_value<=qtl["50%"] ) ] = 'LE1'
  x$expr_class [ which(x$expr_class=='LE' & x$log_value>qtl["50%"] ) ] = 'LE2'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2','ME','HE1','HE2','HE3','HE4'))
  
  return(x)
}

#9 CLASSI ================================================================
set_expression_class_on_posterior9classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class9_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass9_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 9 expression classes
  message(" -- # 9 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value, seq(0,1,0.2))
  qtl = quantile(subset(x, expr_class=='LE')$log_value)
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["20%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["20%"] & x$log_value<=qt["40%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["40%"] & x$log_value<=qt["60%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["60%"] & x$log_value<=qt["80%"]) ] = 'HE4'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["80%"] ) ] = 'HE5'
  
  x$expr_class [ which(x$expr_class=='LE' & x$log_value<=qtl["50%"] ) ] = 'LE1'
  x$expr_class [ which(x$expr_class=='LE' & x$log_value>qtl["50%"] ) ] = 'LE2'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2','ME','HE1','HE2','HE3','HE4', 'HE5'))
  
  return(x)
}

#10 CLASSI ================================================================
set_expression_class_on_posterior10classes <- function(x
                                                      , posterior_cutoff=.9
                                                      , nClass='Class10_bimodals')
{
  setFunc <- get(grep(nClass, ls(pos = 1), value = T))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


setExpressionClass10_bimodals <- function(x, posterior_cutoff=.9)
{
  # Define 10 expression classes
  message(" -- # 10 classes (NE, LE1, LE2, LE3 ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp2(x, ne=T, posterior_cutoff)
  
  qt = quantile(subset(x, expr_class=='HE')$log_value, seq(0,1,0.2))
  qtl = quantile(subset(x, expr_class=='LE')$log_value, seq(0,1,0.33))
  
  x$expr_class [ which(x$expr_class=='HE' & x$log_value<=qt["20%"] ) ] = 'HE1'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["20%"] & x$log_value<=qt["40%"]) ] = 'HE2'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["40%"] & x$log_value<=qt["60%"]) ] = 'HE3'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["60%"] & x$log_value<=qt["80%"]) ] = 'HE4'
  x$expr_class [ which(x$expr_class=='HE' & x$log_value>qt["80%"] ) ] = 'HE5'
  
  x$expr_class [ which(x$expr_class=='LE' & x$log_value<=qtl["33%"] ) ] = 'LE1'
  x$expr_class [ which(x$expr_class=='LE' & x$log_value>qtl["33%"]  & x$log_value<=qtl["66%"]) ] = 'LE2'
  x$expr_class [ which(x$expr_class=='LE' & x$log_value>qtl["66%"] ) ] = 'LE3'
  
  x$expr_class = factor(x$expr_class, levels = c('NE','LE1', 'LE2', 'LE3','ME','HE1','HE2','HE3','HE4', 'HE5'))
  
  return(x)
}







get_mixture_expr_class_bimodals_PROVA <- function(rna
                                                  , sugg.list #+++++++++++++
                                                  , ne_value=0.0
                                                  , NCLASS= 2          #MODIFICA IN BASE AL N CLASSI
                                                  , ncor=2
                                                  , posterior.cutoff = 0.9
                                                  , log_transform=F){
  
  nClass = paste0('Class', NCLASS, '_bimodals')
  
  message(" === FMM and DD === \n",
          "[*] NE threshold: "                , ne_value, "\n",
          "[*] Number of Expression Classes: ", nClass  , "\n",
          " -- Parallelizing "                , ncor    , " cores ...")
  
  samples <- unique(rna[ ,c("SampleID", "type")])
  samples <- unrowname(samples)
  rna <- rna[ ,c("SampleID", "geneID", "value")]
  
  rna$log_value <- NA
  
  if(log_transform) {
    rna$log_value[which(rna$value>ne_value)] <- log2(rna$value[which(rna$value>ne_value)])
  } else {
    rna$log_value[which(rna$value>ne_value)] <- rna$value[which(rna$value>ne_value)]
  }
  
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
    l[which(is.na(l))] <- NULL
    samples <- samples[!samples[, "SampleID"]%in%nm, ]
  }
  
  stats <- lapply(l, function(x) x[1,c('mean1','mean2','st1','st2','lambda1','lambda2')])
  stats <- do.call(rbind,stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID),])
  stats <- unrowname(stats)
  
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[,!colnames(x)%in%c('st1','st2', 'lambda1','lambda2')]) #++++++++'mean1','mean2', 'mean3',
  function_to_apply = get(paste0('set_expression_class_on_posterior', NCLASS , 'classes'))
  l <- suppressMessages(lapply_pb(l, function_to_apply, posterior_cutoff=posterior.cutoff, nClass=nClass))   #MODIFICA IN BASE AL N CLASSI
  
  # rna <- do.call("rbind", l)
  
  return(list( 'expr_class'=l
               ,'mixture_model'=stats))}
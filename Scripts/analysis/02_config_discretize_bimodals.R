# =============================================================================
# Title: Expression Class Discretization for Bimodal Distributions
# Description:
#   Defines functions that discretize gene expression values into 2-10
#   expression classes based on posterior probabilities from a two-component
#   Gaussian mixture model (bimodal fit). The non-expressed (NE) component
#   is first identified via posterior assignment, then the expressed
#   component(s) are split into quantile-based sub-classes.
# Usage:
#   source("Scripts/analysis/02_config_discretize_bimodals.R")
#   Called by the main scGSECA pipeline after mixture model fitting.
# Dependencies:
#   Scripts/noNE_scGSECA_bimodals.R (provides assignToComp2,
#     GMM_posterior_bimodals, lapply_pb)
# =============================================================================

source("Scripts/noNE_scGSECA_bimodals.R")

# --- 2-Class Discretization (NE, E) -----------------------------------------

#' Dispatch wrapper for 2-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior2classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class2_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 2 expression classes (NE, E) for bimodal genes
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, E).
setExpressionClass2_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 2 classes (NE, E)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  x$expr_class[which(x$expr_class != "NE")] <- "E"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "E"))
  return(x)
}

# --- 3-Class Discretization (NE, LE, HE) ------------------------------------

#' Dispatch wrapper for 3-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior3classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class3_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 3 expression classes (NE, LE, HE) for bimodal genes
#'
#' Splits the expressed (ME) component at the median into LE and HE.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, HE).
setExpressionClass3_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 3 classes (NE, LE, HE)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "ME")$log_value)
  x$expr_class[which(x$expr_class == "ME" & x$log_value <= qt["50%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["50%"])] <- "HE"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "HE"))
  return(x)
}

# --- 4-Class Discretization (NE, LE, ME, HE) --------------------------------

#' Dispatch wrapper for 4-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior4classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class4_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 4 expression classes (NE, LE, ME, HE) for bimodal genes
#'
#' Uses the three natural components from the bimodal assignment directly.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE).
setExpressionClass4_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 4 classes (NE, LE, ME, HE)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE"))
  return(x)
}

# --- 5-Class Discretization (NE, LE, ME, HE1, HE2) -------------------------

#' Dispatch wrapper for 5-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior5classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class5_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 5 expression classes (NE, LE, ME, HE1, HE2) for bimodal genes
#'
#' Splits the HE component at the median into HE1 and HE2.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE1, HE2).
setExpressionClass5_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 5 classes (NE, LE, ME, HE1, HE2)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "HE")$log_value)
  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["50%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["50%"])] <- "HE2"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE1", "HE2"))
  return(x)
}

# --- 6-Class Discretization (NE, LE, ME, HE1, HE2, HE3) --------------------

#' Dispatch wrapper for 6-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior6classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class6_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 6 expression classes (NE, LE, ME, HE1, HE2, HE3) for bimodal genes
#'
#' Splits the HE component into terciles.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE1, HE2, HE3).
setExpressionClass6_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 6 classes (NE, LE, ME, HE1, HE2, HE3)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "HE")$log_value, seq(0, 1, 0.33))
  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["33%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["33%"] & x$log_value <= qt["66%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["66%"])] <- "HE3"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE1", "HE2", "HE3"))
  return(x)
}

# --- 7-Class Discretization (NE, LE, ME, HE1, HE2, HE3, HE4) ---------------

#' Dispatch wrapper for 7-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior7classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class7_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 7 expression classes (NE, LE, ME, HE1-HE4) for bimodal genes
#'
#' Splits the HE component into quartiles.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE1-HE4).
setExpressionClass7_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "HE")$log_value)
  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["25%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["25%"] & x$log_value <= qt["50%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["50%"] & x$log_value <= qt["75%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["75%"])] <- "HE4"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE1", "HE2", "HE3", "HE4"))
  return(x)
}

# --- 8-Class Discretization (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4) ---------

#' Dispatch wrapper for 8-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior8classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class8_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 8 expression classes (NE, LE1, LE2, ME, HE1-HE4) for bimodal genes
#'
#' Splits HE into quartiles and LE at the median.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE1, LE2, ME, HE1-HE4).
setExpressionClass8_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 8 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "HE")$log_value)
  qtl <- quantile(subset(x, expr_class == "LE")$log_value)
  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["25%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["25%"] & x$log_value <= qt["50%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["50%"] & x$log_value <= qt["75%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["75%"])] <- "HE4"
  x$expr_class[which(x$expr_class == "LE" & x$log_value <= qtl["50%"])] <- "LE1"
  x$expr_class[which(x$expr_class == "LE" & x$log_value > qtl["50%"])] <- "LE2"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE1", "LE2", "ME", "HE1", "HE2", "HE3", "HE4"))
  return(x)
}

# --- 9-Class Discretization (NE, LE1, LE2, ME, HE1-HE5) --------------------

#' Dispatch wrapper for 9-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior9classes <- function(x,
                                                     posterior_cutoff = 0.9,
                                                     nClass = "Class9_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 9 expression classes (NE, LE1, LE2, ME, HE1-HE5) for bimodal genes
#'
#' Splits HE into quintiles and LE at the median.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE1, LE2, ME, HE1-HE5).
setExpressionClass9_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 9 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "HE")$log_value, seq(0, 1, 0.2))
  qtl <- quantile(subset(x, expr_class == "LE")$log_value)
  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["20%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["20%"] & x$log_value <= qt["40%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["40%"] & x$log_value <= qt["60%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["60%"] & x$log_value <= qt["80%"])] <- "HE4"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["80%"])] <- "HE5"
  x$expr_class[which(x$expr_class == "LE" & x$log_value <= qtl["50%"])] <- "LE1"
  x$expr_class[which(x$expr_class == "LE" & x$log_value > qtl["50%"])] <- "LE2"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE1", "LE2", "ME", "HE1", "HE2", "HE3", "HE4", "HE5"))
  return(x)
}

# --- 10-Class Discretization (NE, LE1-LE3, ME, HE1-HE5) --------------------

#' Dispatch wrapper for 10-class bimodal discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior10classes <- function(x,
                                                      posterior_cutoff = 0.9,
                                                      nClass = "Class10_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 10 expression classes (NE, LE1-LE3, ME, HE1-HE5) for bimodal genes
#'
#' Splits HE into quintiles and LE into terciles.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign NE.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE1-LE3, ME, HE1-HE5).
setExpressionClass10_bimodals <- function(x, posterior_cutoff = 0.9) {
  message(" -- # 10 classes (NE, LE1, LE2, LE3, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp2(x, ne = TRUE, posterior_cutoff)
  qt <- quantile(subset(x, expr_class == "HE")$log_value, seq(0, 1, 0.2))
  qtl <- quantile(subset(x, expr_class == "LE")$log_value, seq(0, 1, 0.33))
  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["20%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["20%"] & x$log_value <= qt["40%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["40%"] & x$log_value <= qt["60%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["60%"] & x$log_value <= qt["80%"])] <- "HE4"
  x$expr_class[which(x$expr_class == "HE" & x$log_value > qt["80%"])] <- "HE5"
  x$expr_class[which(x$expr_class == "LE" & x$log_value <= qtl["33%"])] <- "LE1"
  x$expr_class[which(x$expr_class == "LE" & x$log_value > qtl["33%"] & x$log_value <= qtl["66%"])] <- "LE2"
  x$expr_class[which(x$expr_class == "LE" & x$log_value > qtl["66%"])] <- "LE3"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE1", "LE2", "LE3", "ME", "HE1", "HE2", "HE3", "HE4", "HE5"))
  return(x)
}

# --- Main Pipeline Function: FMM + Discretization ---------------------------

#' Fit bimodal mixture models and discretize expression classes
#'
#' For each sample, fits a two-component Gaussian mixture model (GMM) to
#' log-transformed expression values, then assigns cells to expression
#' classes using posterior probabilities.
#'
#' @param rna  Data frame with columns SampleID, type, geneID, value.
#' @param sugg.list  Named list of suggested starting parameters per sample.
#' @param ne_value  Threshold below which values are considered non-expressed.
#' @param NCLASS  Integer, number of expression classes (2-10).
#' @param ncor  Integer, number of CPU cores for parallel computation.
#' @param posterior.cutoff  Minimum posterior probability for class assignment.
#' @param log_transform  Logical, whether to log2-transform values.
#' @return A list with two elements:
#'   \item{expr_class}{List of data frames per sample with expression classes.}
#'   \item{mixture_model}{Data frame of mixture model statistics per sample.}
get_mixture_expr_class_bimodals_PROVA <- function(rna,
                                                  sugg.list,
                                                  ne_value = 0.0,
                                                  NCLASS = 2,
                                                  ncor = 2,
                                                  posterior.cutoff = 0.9,
                                                  log_transform = FALSE) {

  nClass <- paste0("Class", NCLASS, "_bimodals")

  message(" === FMM and DD === \n",
          "[*] NE threshold: ",                 ne_value, "\n",
          "[*] Number of Expression Classes: ", nClass,   "\n",
          " -- Parallelizing ",                 ncor,     " cores ...")

  samples <- unique(rna[, c("SampleID", "type")])
  samples <- unrowname(samples)
  rna <- rna[, c("SampleID", "geneID", "value")]

  rna$log_value <- NA

  if (log_transform) {
    rna$log_value[which(rna$value > ne_value)] <- log2(rna$value[which(rna$value > ne_value)])
  } else {
    rna$log_value[which(rna$value > ne_value)] <- rna$value[which(rna$value > ne_value)]
  }

  message("[*] FMM Getting thresholds ...")

  l <- dlply(rna[, c("SampleID", "geneID", "log_value")], ~SampleID,
             function(x) x[, c("geneID", "log_value")])

  if (.Platform$OS.type == "unix") {
    l <- mcmapply(function(x, y) {
      tryCatch(GMM_posterior_bimodals(x, y), error = function(x) return(NA))
    },
    mc.silent = TRUE, mc.cores = ncor, x = l, y = sugg.list, SIMPLIFY = FALSE)
  } else {
    sfInit(parallel = TRUE, cpus = ncor, type = "SOCK")
    sfLibrary(mixtools)
    sfLibrary(plyr)
    sfExport(list = c("GMM_posterior"))
    sfClusterSetupRNG()
    l <- sfLapply(l, function(x) {
      tryCatch(GMM_posterior_bimodals(x), error = function(x) return(NA))
    })
    sfStop()
  }

  # Remove samples that failed mixture fitting
  n_na <- length(which(is.na(l)))
  if (n_na != 0) {
    warning(paste0(" -- Excluding ", n_na, " samples not fitted by the mixture"))
    nm <- names(which(is.na(l)))
    l[which(is.na(l))] <- NULL
    samples <- samples[!samples[, "SampleID"] %in% nm, ]
  }

  # Extract mixture model statistics
  stats <- lapply(l, function(x) x[1, c("mean1", "mean2", "st1", "st2", "lambda1", "lambda2")])
  stats <- do.call(rbind, stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID), ])
  stats <- unrowname(stats)

  # Assign expression classes based on posterior probabilities
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[, !colnames(x) %in% c("st1", "st2", "lambda1", "lambda2")])
  function_to_apply <- get(paste0("set_expression_class_on_posterior", NCLASS, "classes"))
  l <- suppressMessages(lapply_pb(l, function_to_apply,
                                  posterior_cutoff = posterior.cutoff,
                                  nClass = nClass))

  return(list("expr_class" = l,
              "mixture_model" = stats))
}

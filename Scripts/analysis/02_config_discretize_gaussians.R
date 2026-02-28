# =============================================================================
# Title: Expression Class Discretization for Gaussian (Unimodal) Distributions
# Description:
#   Defines functions that discretize gene expression values into 2-10
#   expression classes based on posterior probabilities from a single-component
#   Gaussian mixture model. The non-expressed (NE) component is first
#   identified via posterior assignment, then the expressed (ME) component
#   is split into quantile-based sub-classes.
# Usage:
#   source("Scripts/analysis/02_config_discretize_gaussians.R")
#   Called by the main scGSECA pipeline after mixture model fitting.
# Dependencies:
#   Scripts/noNE_scGSECA_gaussian.R (provides assignToComp1,
#     GMM_posterior_gaussian, lapply_pb)
# =============================================================================

source("Scripts/noNE_scGSECA_gaussian.R")

# --- 2-Class Discretization (NE, E) -----------------------------------------

#' Dispatch wrapper for 2-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_2classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class2_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 2 expression classes (NE, E) for Gaussian genes
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, E).
setExpressionClass2_gaussian <- function(x, ...) {
  message(" -- # 2 classes (NE, E)")
  x <- assignToComp1(x, ne = TRUE, ...)
  x$expr_class[which(x$expr_class != "NE")] <- "E"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "E"))
  return(x)
}

# --- 3-Class Discretization (NE, LE, HE) ------------------------------------

#' Dispatch wrapper for 3-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_3classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class3_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 3 expression classes (NE, LE, HE) for Gaussian genes
#'
#' Splits the expressed (ME) component at the median.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, HE).
setExpressionClass3_gaussian <- function(x, ...) {
  message(" -- # 3 classes (NE, LE, HE)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value)
  x$expr_class[which(x$expr_class == "ME" & x$log_value <= qt["50%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["50%"])] <- "HE"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "HE"))
  return(x)
}

# --- 4-Class Discretization (NE, LE, ME, HE) --------------------------------

#' Dispatch wrapper for 4-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_4classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class4_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 4 expression classes (NE, LE, ME, HE) for Gaussian genes
#'
#' Splits the ME component into terciles, assigning the lower and upper
#' thirds to LE and HE respectively.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE).
setExpressionClass4_gaussian <- function(x, ...) {
  message(" -- # 4 classes (NE, LE, ME, HE)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.33))
  x$expr_class[which(x$expr_class == "ME" & x$log_value <= qt["33%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["66%"])] <- "HE"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE"))
  return(x)
}

# --- 5-Class Discretization (NE, LE, ME, HE1, HE2) -------------------------

#' Dispatch wrapper for 5-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_5classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class5_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 5 expression classes (NE, LE, ME, HE1, HE2) for Gaussian genes
#'
#' Splits the ME component using quartile boundaries.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE1, HE2).
setExpressionClass5_gaussian <- function(x, ...) {
  message(" -- # 5 classes (NE, LE, ME, HE1, HE2)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value)
  x$expr_class[which(x$expr_class == "ME" & x$log_value <= qt["25%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["50%"] & x$log_value <= qt["75%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["75%"])] <- "HE2"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE1", "HE2"))
  return(x)
}

# --- 6-Class Discretization (NE, LE, ME, HE1, HE2, HE3) --------------------

#' Dispatch wrapper for 6-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_6classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class6_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 6 expression classes (NE, LE, ME, HE1, HE2, HE3) for Gaussian genes
#'
#' Splits the ME component using quintile boundaries.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE1-HE3).
setExpressionClass6_gaussian <- function(x, ...) {
  message(" -- # 6 classes (NE, LE, ME, HE1, HE2, HE3)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.2))
  x$expr_class[which(x$expr_class == "ME" & x$log_value <= qt["20%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["40%"] & x$log_value <= qt["60%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["60%"] & x$log_value <= qt["80%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["80%"])] <- "HE3"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE1", "HE2", "HE3"))
  return(x)
}

# --- 7-Class Discretization (NE, LE, ME, HE1, HE2, HE3, HE4) ---------------

#' Dispatch wrapper for 7-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_7classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class7_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 7 expression classes (NE, LE, ME, HE1-HE4) for Gaussian genes
#'
#' Splits the ME component into 6 bins using 16% quantile steps.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE, ME, HE1-HE4).
setExpressionClass7_gaussian <- function(x, ...) {
  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.16))
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["0%"] & x$log_value <= qt["16%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["16%"] & x$log_value <= qt["32%"])] <- "ME"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["32%"] & x$log_value <= qt["48%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["48%"] & x$log_value <= qt["64%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["64%"] & x$log_value <= qt["80%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["80%"])] <- "HE4"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE", "ME", "HE1", "HE2", "HE3", "HE4"))
  return(x)
}

# --- 8-Class Discretization (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4) ---------

#' Dispatch wrapper for 8-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_8classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class8_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 8 expression classes (NE, LE1, LE2, ME, HE1-HE4) for Gaussian genes
#'
#' Splits the ME component into 7 bins using 14% quantile steps.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE1, LE2, ME, HE1-HE4).
setExpressionClass8_gaussian <- function(x, ...) {
  message(" -- # 8 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.14))
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["0%"] & x$log_value <= qt["14%"])] <- "LE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["14%"] & x$log_value <= qt["28%"])] <- "LE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["42%"] & x$log_value <= qt["56%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["56%"] & x$log_value <= qt["70%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["70%"] & x$log_value <= qt["84%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["84%"])] <- "HE4"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE1", "LE2", "ME", "HE1", "HE2", "HE3", "HE4"))
  return(x)
}

# --- 9-Class Discretization (NE, LE1, LE2, ME, HE1-HE5) --------------------

#' Dispatch wrapper for 9-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_9classes <- function(x,
                                                               posterior_cutoff = 0.9,
                                                               nClass = "Class9_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 9 expression classes (NE, LE1, LE2, ME, HE1-HE5) for Gaussian genes
#'
#' Splits the ME component into 8 bins using 12.5% quantile steps.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE1, LE2, ME, HE1-HE5).
setExpressionClass9_gaussian <- function(x, ...) {
  message(" -- # 9 classes (NE, LE1, LE2, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.125))
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["0%"] & x$log_value <= qt["12.5%"])] <- "LE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["12.5%"] & x$log_value <= qt["25%"])] <- "LE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["37.5%"] & x$log_value <= qt["50%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["50%"] & x$log_value <= qt["62.5%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["62.5%"] & x$log_value <= qt["75%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["75%"] & x$log_value <= qt["87.5%"])] <- "HE4"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["87.5%"])] <- "HE5"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE1", "LE2", "ME", "HE1", "HE2", "HE3", "HE4", "HE5"))
  return(x)
}

# --- 10-Class Discretization (NE, LE1-LE3, ME, HE1-HE5) --------------------

#' Dispatch wrapper for 10-class Gaussian discretization
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param posterior_cutoff  Minimum posterior probability to assign a class.
#' @param nClass  Character string identifying the class-setting function.
#' @return Data frame with an \code{expr_class} factor column added.
set_expression_class_on_posterior_gaussian_10classes <- function(x,
                                                                posterior_cutoff = 0.9,
                                                                nClass = "Class10_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}

#' Assign 10 expression classes (NE, LE1-LE3, ME, HE1-HE5) for Gaussian genes
#'
#' Splits the ME component into 9 bins using 11% quantile steps.
#'
#' @param x  Data frame with columns geneID, log_value, and posterior columns.
#' @param ...  Additional arguments passed to assignToComp1.
#' @return Data frame with \code{expr_class} factor (levels: NE, LE1-LE3, ME, HE1-HE5).
setExpressionClass10_gaussian <- function(x, ...) {
  message(" -- # 10 classes (NE, LE1, LE2, LE3, ME, HE1, HE2, HE3, HE4, HE5)")
  x <- assignToComp1(x, ne = TRUE, ...)
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.11))
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["0%"] & x$log_value <= qt["11%"])] <- "LE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["11%"] & x$log_value <= qt["22%"])] <- "LE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["22%"] & x$log_value <= qt["33%"])] <- "LE3"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["44%"] & x$log_value <= qt["55%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["55%"] & x$log_value <= qt["66%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["66%"] & x$log_value <= qt["77%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["77%"] & x$log_value <= qt["88%"])] <- "HE4"
  x$expr_class[which(x$expr_class == "ME" & x$log_value > qt["88%"])] <- "HE5"
  x$expr_class <- factor(x$expr_class, levels = c("NE", "LE1", "LE2", "LE3", "ME", "HE1", "HE2", "HE3", "HE4", "HE5"))
  return(x)
}

# --- Main Pipeline Function: FMM + Discretization ---------------------------

#' Fit Gaussian mixture models and discretize expression classes
#'
#' For each sample, fits a single-component Gaussian mixture model (GMM) to
#' log2-transformed expression values, then assigns cells to expression
#' classes using posterior probabilities.
#'
#' @param rna  Data frame with columns SampleID, type, geneID, value.
#' @param ne_value  Threshold below which values are considered non-expressed.
#' @param NCLASS  Integer, number of expression classes (2-10).
#' @param ncor  Integer, number of CPU cores for parallel computation.
#' @param posterior.cutoff  Minimum posterior probability for class assignment.
#' @return A list with two elements:
#'   \item{expr_class}{List of data frames per sample with expression classes.}
#'   \item{mixture_model}{Data frame of mixture model statistics per sample.}
get_mixture_expr_class_gaussian <- function(rna,
                                            ne_value = 0.0,
                                            NCLASS = 2,
                                            ncor = 2,
                                            posterior.cutoff = 0.9) {

  nClass <- paste0("Class", NCLASS, "_gaussian")

  message(" === FMM and DD === \n",
          "[*] NE threshold: ",                 ne_value, "\n",
          "[*] Number of Expression Classes: ", nClass,   "\n",
          " -- Parallelizing ",                 ncor,     " cores ...")

  samples <- unique(rna[, c("SampleID", "type")])
  samples <- unrowname(samples)
  rna <- rna[, c("SampleID", "geneID", "value")]

  rna$log_value <- NA
  rna$log_value[which(rna$value > ne_value)] <- log2(rna$value[which(rna$value > ne_value)])

  message("[*] FMM Getting thresholds ...")

  l <- dlply(rna[, c("SampleID", "geneID", "log_value")], ~SampleID,
             function(x) x[, c("geneID", "log_value")])

  if (.Platform$OS.type == "unix") {
    l <- mcmapply(function(x) {
      tryCatch(GMM_posterior_gaussian(x), error = function(x) return(NA))
    },
    mc.silent = TRUE, mc.cores = ncor, x = l, SIMPLIFY = FALSE)
  } else {
    sfInit(parallel = TRUE, cpus = ncor, type = "SOCK")
    sfLibrary(mixtools)
    sfLibrary(plyr)
    sfExport(list = c("GMM_posterior"))
    sfClusterSetupRNG()
    l <- sfLapply(l, function(x) {
      tryCatch(GMM_posterior_gaussian(x), error = function(x) return(NA))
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
  stats <- lapply(l, function(x) x[1, c("mean1", "st1", "lambda1")])
  stats <- do.call(rbind, stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID), ])
  stats <- unrowname(stats)

  # Assign expression classes based on posterior probabilities
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[, !colnames(x) %in% c("st1", "st2", "lambda1", "lambda2")])
  function_to_apply <- get(paste0("set_expression_class_on_posterior_gaussian_", NCLASS, "classes"))
  l <- suppressMessages(lapply_pb(l, function_to_apply,
                                  posterior_cutoff = posterior.cutoff,
                                  nClass = nClass))

  return(list("expr_class" = l,
              "mixture_model" = stats))
}

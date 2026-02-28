# =============================================================================
# Title: GMM Component Analysis with Bootstrapping (Version 2)
# Description:
#   Fits Gaussian mixture models (GMM) with 1 and 2 components to
#   per-sample gene expression distributions. Computes AIC and BIC for
#   model selection. This version filters out non-positive log-values
#   (log_value > 0), uses normalization-aware log transformation, and
#   applies tighter iteration limits for faster convergence.
# Usage:
#   source("Scripts/analysis/01_preprocessing_FMM_component_analysis_internal_boot-2.R")
#   Called by 01_preprocessing_runFittingGMM_selection.R
# Dependencies:
#   MASS, mixtools, plyr, parallel, reshape2, ggplot2, RColorBrewer
# =============================================================================

# --- Libraries ---------------------------------------------------------------

library(MASS)
library(mixtools)
library(plyr)
library(parallel)
library(reshape2)
library(ggplot2)
library(RColorBrewer)

# --- Information Criteria ----------------------------------------------------

#' Compute corrected AIC for a mixture model or single distribution
#'
#' Applies the corrected Akaike Information Criterion (AICc) to objects
#' of class \code{mixEM} or to single-distribution fits.
#'
#' @param mixM  A fitted mixture model object (class \code{mixEM}) or a
#'   single-distribution fit with a \code{$loglik} slot.
#' @param mixture  Logical. If TRUE, compute K from the mixture components;
#'   if FALSE, use K = 2 (mean + sd for a single normal).
#' @return Numeric AICc value.
mix_AIC <- function(mixM, mixture = TRUE) {
  loglikelihood <- mixM$loglik
  if (!mixture) {
    K <- 2
  } else {
    K <- length(mixM$mu) + length(mixM$sigma) + length(mixM$lambda) - 1
  }
  aic <- 2 * K * length(mixM$x) / (length(mixM$x) - K - 1) - 2 * loglikelihood
  return(aic)
}

#' Compute BIC for a mixture model or single distribution
#'
#' Applies the Schwarz Bayesian Information Criterion to objects
#' of class \code{mixEM} or to single-distribution fits.
#'
#' @param mixM  A fitted mixture model object (class \code{mixEM}) or a
#'   single-distribution fit with a \code{$loglik} slot.
#' @param mixture  Logical. If TRUE, compute K from the mixture components;
#'   if FALSE, use K = 2.
#' @return Numeric BIC value.
mix_BIC <- function(mixM, mixture = TRUE) {
  loglikelihood <- mixM$loglik
  if (!mixture) {
    bic <- 2 * log(length(mixM$n)) - 2 * loglikelihood
  } else {
    K <- length(mixM$mu) + length(mixM$sigma) + length(mixM$lambda) - 1
    bic <- K * log(length(mixM$x)) - 2 * loglikelihood
  }
  return(bic)
}

# --- Single-Component GMM ---------------------------------------------------

#' Fit a single-component Gaussian distribution
#'
#' Fits a normal distribution to expressed (non-NA, finite, positive)
#' log-values and returns information criteria.
#'
#' @param x  Data frame with at least a \code{log_value} column.
#' @return Data frame (one row) with columns AIC, BIC, LogLik, n_comp,
#'   mu, sd, lambda.
GMM_1 <- function(x) {
  x <- subset(x, !is.na(log_value) & is.finite(log_value) & log_value > 0)

  normMix <- NA
  loop <- 0
  while (loop <= 15) {
    normMix <- fitdistr(na.omit(x$log_value), "normal")
    loop <- loop + 1
  }

  x$AIC <- mix_AIC(normMix, mixture = FALSE)
  x$BIC <- mix_BIC(normMix, mixture = FALSE)
  x$LogLik <- normMix$loglik
  x$n_comp <- 1
  x$mu <- normMix$estimate[1]
  x$sd <- normMix$estimate[2]
  x$lambda <- 1

  return(unique(x[, grep("AIC|BIC|LogLik|n_comp|mu|sd|lambda", colnames(x))]))
}

# --- Two-Component GMM ------------------------------------------------------

#' Fit a two-component Gaussian mixture model with separation constraints
#'
#' Iteratively fits a 2-component normal mixture via EM until the components
#' satisfy separation constraints (mean1 + sigma1 < mean2) and minimum
#' mixing proportions (lambda >= 0.1). Uses a tighter iteration limit
#' than version 1 for faster convergence.
#'
#' @param x  Data frame with at least a \code{log_value} column.
#' @param iterations  Maximum number of fitting attempts before stopping.
#' @param nm_k  Number of mixture components (fixed at 2).
#' @param nm_fast  Logical, use fast EM variant.
#' @param nm_maxit  Maximum EM iterations per attempt.
#' @param nm_epsilon  Convergence tolerance for EM.
#' @return Data frame (one row) with columns AIC, BIC, LogLik, n_comp,
#'   mu (list), sd (list), lambda (list).
GMM_2 <- function(x,
                  iterations = 10,
                  nm_k = 2,
                  nm_fast = TRUE,
                  nm_maxit = 10000,
                  nm_epsilon = 0.001) {

  x <- subset(x, !is.na(log_value) & is.finite(log_value) & log_value > 0)

  normMix <- NA
  infloop <- 0
  threshold_1 <- 1
  threshold_2 <- 0
  lambda1 <- 0.05
  lambda2 <- 0.001

  while ((threshold_1 > threshold_2) | (lambda1 < 0.1) | (lambda2 < lambda1)) {

    normMix <- tryCatch(
      normalmixEM(x$log_value,
                  k       = nm_k,
                  fast    = nm_fast,
                  maxit   = nm_maxit,
                  epsilon = nm_epsilon,
                  verb    = FALSE,
                  arbmean = TRUE),
      error = function(e) "failed"
    )

    if (normMix != "failed") {
      mean_1 <- min(normMix$mu)
      mean_2 <- max(normMix$mu)
      lambda1 <- normMix$lambda[which.min(normMix$mu)]
      lambda2 <- normMix$lambda[which.max(normMix$mu)]
      threshold_1 <- mean_1 + normMix$sigma[which.min(normMix$mu)]
      threshold_2 <- mean_2 - normMix$sigma[which.max(normMix$mu)]

      x$AIC <- mix_AIC(normMix)
      x$BIC <- mix_BIC(normMix)
      x$LogLik <- normMix$loglik
    }

    infloop <- infloop + 1
    if (infloop > iterations) {
      stop("no passing filter GMM")
    }
  }

  x$AIC <- mix_AIC(normMix, mixture = TRUE)
  x$BIC <- mix_BIC(normMix, mixture = TRUE)
  x$LogLik <- normMix$loglik
  x$n_comp <- 2

  ordering <- order(normMix$mu)
  x$mu <- list(normMix$mu[ordering])
  x$sd <- list(normMix$sigma[ordering])
  x$lambda <- list(normMix$lambda[ordering])

  return(unique(x[, grep("AIC|BIC|LogLik|n_comp|mu|sd|lambda", colnames(x))]))
}

# --- Three-Component GMM ----------------------------------------------------

#' Fit a three-component Gaussian mixture model with separation constraints
#'
#' Iteratively fits a 3-component normal mixture via EM until the components
#' satisfy pairwise separation constraints and minimum mixing proportions.
#'
#' @param x  Data frame with at least a \code{log_value} column.
#' @param iterations  Maximum number of fitting attempts before stopping.
#' @param nm_k  Number of mixture components (fixed at 3).
#' @param nm_fast  Logical, use fast EM variant.
#' @param nm_maxit  Maximum EM iterations per attempt.
#' @param nm_epsilon  Convergence tolerance for EM.
#' @return Data frame (one row) with columns AIC, BIC, LogLik, n_comp,
#'   mu (list), sd (list), lambda (list).
GMM_3 <- function(x,
                  iterations = 10,
                  nm_k = 3,
                  nm_fast = TRUE,
                  nm_maxit = 10000,
                  nm_epsilon = 0.001) {

  x <- subset(x, !is.na(log_value) & is.finite(log_value))

  normMix <- NA
  infloop <- 0
  threshold_1 <- 1
  threshold_2 <- 0
  threshold_3 <- 3
  threshold_4 <- 2

  lambda1 <- 0.05
  lambda2 <- 0.001
  lambda3 <- 0.001

  while ((threshold_1 > threshold_2) | (threshold_3 > threshold_4) |
         (lambda1 < 0.1) | (lambda2 < lambda1) | (lambda3 < lambda2)) {

    normMix <- tryCatch(
      normalmixEM(x$log_value,
                  k       = nm_k,
                  fast    = nm_fast,
                  maxit   = nm_maxit,
                  epsilon = nm_epsilon,
                  verb    = FALSE,
                  arbmean = TRUE),
      error = function(e) "failed"
    )

    if (normMix != "failed") {
      ordering <- order(normMix$mu)
      normMix$mu     <- normMix$mu[ordering]
      normMix$sigma  <- normMix$sigma[ordering]
      normMix$lambda <- normMix$lambda[ordering]

      mean_1 <- normMix$mu[1]
      mean_2 <- normMix$mu[2]
      mean_3 <- normMix$mu[3]

      lambda1 <- normMix$lambda[1]
      lambda2 <- normMix$lambda[2]
      lambda3 <- normMix$lambda[3]

      st1 <- normMix$sigma[1]
      st2 <- normMix$sigma[2]
      st3 <- normMix$sigma[3]

      threshold_1 <- mean_1 + st1
      threshold_2 <- mean_2 - st2
      threshold_3 <- mean_2 + st2
      threshold_4 <- mean_3 - st3

      x$AIC <- mix_AIC(normMix)
      x$BIC <- mix_BIC(normMix)
      x$LogLik <- normMix$loglik
    }

    infloop <- infloop + 1
    if (infloop > iterations) {
      stop("no passing filter GMM")
    }
  }

  x$AIC <- mix_AIC(normMix, mixture = TRUE)
  x$BIC <- mix_BIC(normMix, mixture = TRUE)
  x$LogLik <- normMix$loglik
  x$n_comp <- 3

  x$mu <- list(normMix$mu)
  x$sd <- list(normMix$sigma)
  x$lambda <- list(normMix$lambda)

  return(unique(x[, grep("AIC|BIC|LogLik|n_comp|mu|sd|lambda", colnames(x))]))
}

# --- Bootstrap Evaluation ---------------------------------------------------

#' Evaluate mixture models with 1 and 2 components across all samples
#'
#' For each sample (column) in the expression matrix, fits 1- and 2-component
#' GMMs and returns information criteria for model comparison. Supports
#' normalization-aware log transformation.
#'
#' @param data  Expression matrix (genes x samples), with gene names as
#'   rownames and sample names as colnames.
#' @param normalization  Character string indicating the normalization type
#'   (e.g., "TPM", "logTPM"). If it contains "log", values are used as-is;
#'   otherwise, log2 transformation is applied.
#' @param nc  Integer, number of cores when \code{set.cores = "manual"}.
#' @param set.cores  Either "manual" (use nc) or "auto" (detect available).
#' @param ne_value  Non-expressed threshold (values <= ne_value are excluded).
#' @return Data frame with columns sampleID, n_comp, AIC, BIC, LogLik,
#'   mu, sd, lambda for each sample and component model.
mixture_information_criteria_for_eval <- function(data,
                                                  normalization = "TPM",
                                                  nc = 2,
                                                  set.cores = "manual",
                                                  ne_value = 0.01) {

  lm <- lapply_pb(seq_len(ncol(data)), function(i) {
    if (grepl("log", normalization, ignore.case = TRUE)) {
      cbind.data.frame("geneID" = rownames(data), "log_value" = data[, i])
    } else {
      cbind.data.frame("geneID" = rownames(data), "log_value" = log2(data[, i]))
    }
  })
  lm <- lapply(lm, unrowname)
  names(lm) <- colnames(data)

  gc(verbose = FALSE)

  message("[*] Get Mixtures up to 2 components ====")

  if (set.cores == "auto") {
    ncor <- detectCores()
    message("-- Parallelizing, ", ncor, " cores detected ... ")
  } else if (set.cores == "manual") {
    ncor <- nc
    message("-- Parallelizing, ", ncor, " cores ... ")
  }

  GMM_1_trycatch <- function(x) {
    tryCatch(GMM_1(x), error = function(x) return(NA))
  }

  GMM_2_trycatch <- function(x, nm_k) {
    tryCatch(GMM_2(x, nm_k = 2), error = function(x) return(NA))
  }

  s <- list()

  message("[*] GMM 1 component ...")
  s[[1]] <- mclapply(lm, GMM_1_trycatch, mc.cores = ncor, mc.silent = TRUE)

  message("[*] GMM 2 component ...")
  s[[2]] <- mclapply(lm, GMM_2_trycatch, mc.cores = ncor, mc.silent = TRUE)

  # Aggregate results and remove failed fits
  s <- lapply(s, function(el) {
    na <- which(sapply(el, length) != 7)
    if (length(na) > 0) el <- el[-na]
    el <- names_to_column(el)
    el <- do.call(rbind.data.frame, el)
    return(el)
  })

  df <- do.call(rbind.data.frame, s)
  return(df)
}

# --- Utility -----------------------------------------------------------------

#' Add list element names as a column
#'
#' Takes a named list of data frames and adds the list name as a
#' \code{sampleID} column to each element.
#'
#' @param mylist  Named list of data frames.
#' @return Named list of data frames, each with an added \code{sampleID} column.
names_to_column <- function(mylist) {
  mapply(function(x, y) {
    x$sampleID <- y
    return(x)
  }, mylist, names(mylist), SIMPLIFY = FALSE)
}

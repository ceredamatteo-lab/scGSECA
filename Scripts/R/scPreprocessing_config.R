# =============================================================================
# scPreprocessing_config.R
#
# Preprocessing configuration for scGSECA (single-cell Gene Set Enrichment
# Class Analysis). Provides functions for Gaussian Mixture Model (GMM) fitting,
# information criterion computation (AIC / BIC), and bootstrapped model
# selection to determine the optimal number of mixture components per gene.
#
# Dependencies: MASS, broom, Scripts/R/scGSECA_general_config.R
# =============================================================================

# --- Resources ---------------------------------------------------------------

source("Scripts/R/scGSECA_general_config.R")

library(MASS)
library(broom)

# --- Utility Functions -------------------------------------------------------

#' Add list element names as a column
#'
#' For each element of a named list of data frames, adds a \code{sampleID}
#' column whose value is the element name.
#'
#' @param mylist A named list of data frames.
#' @return The same list with a \code{sampleID} column appended to every
#'   element.
names_to_column <- function(mylist) {
  mapply(
    function(x, y) {
      x$sampleID <- y
      return(x)
    },
    mylist,
    names(mylist),
    SIMPLIFY = FALSE
  )
}

# --- Information Criteria ----------------------------------------------------

#' Corrected Akaike Information Criterion (AICc) for mixture models
#'
#' Computes the small-sample-corrected AIC for an object of class
#' \code{mixEM} (from \pkg{mixtools}) or for a single-distribution fit stored
#' in a compatible list structure.
#'
#' @param mixM  A fitted mixture model (class \code{mixEM}) or a list with
#'   elements \code{loglik} and \code{x} (or \code{n}).
#' @param mixture Logical; if \code{TRUE} (default) the model is treated as a
#'   mixture, otherwise as a single normal distribution.
#' @return A single numeric AICc value.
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

#' Bayesian Information Criterion (BIC) for mixture models
#'
#' Computes Schwarz's BIC for an object of class \code{mixEM} or for a
#' single-distribution fit.
#'
#' @param mixM  A fitted mixture model (class \code{mixEM}) or compatible list.
#' @param mixture Logical; if \code{TRUE} (default) the model is treated as a
#'   mixture, otherwise as a single normal distribution.
#' @return A single numeric BIC value.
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

# --- GMM Fitting Functions ---------------------------------------------------

#' Fit a single-component Gaussian to log-transformed expression values
#'
#' Fits a univariate normal distribution to the \code{log_value} column of the
#' input data frame using \code{\link[MASS]{fitdistr}}, then returns a
#' one-row summary with AIC, BIC, log-likelihood, and parameter estimates.
#'
#' @param x A data frame with at least a \code{log_value} column.
#' @return A one-row data frame with columns \code{AIC}, \code{BIC},
#'   \code{LogLik}, \code{n_comp}, \code{mu}, \code{sd}, and \code{lambda}.
GMM_1 <- function(x) {
  x <- subset(x, !is.na(log_value) & is.finite(log_value))

  normMix <- NA
  for (loop in seq_len(15)) {
    normMix <- fitdistr(na.omit(x$log_value), "normal")
  }

  x$AIC    <- mix_AIC(normMix, mixture = FALSE)
  x$BIC    <- mix_BIC(normMix, mixture = FALSE)
  x$LogLik <- normMix$loglik
  x$n_comp <- 1

  x$mu     <- normMix$estimate[1]
  x$sd     <- normMix$estimate[2]
  x$lambda <- 1

  return(unique(x[, grep("AIC|BIC|LogLik|n_comp|mu|sd|lambda", colnames(x))]))
}

#' Fit a two-component Gaussian Mixture Model to log-transformed expression
#'
#' Repeatedly calls \code{normalmixEM} from \pkg{mixtools} until the fitted
#' components satisfy separation and mixing-weight constraints, or until the
#' maximum number of iterations is exceeded.
#'
#' @param x          A data frame with at least a \code{log_value} column.
#' @param iterations Maximum number of restarts allowed (default 10).
#' @param nm_k       Number of mixture components (default 2).
#' @param nm_fast    Logical; use the fast EM variant (default \code{TRUE}).
#' @param nm_maxit   Maximum EM iterations per restart (default 10 000).
#' @param nm_epsilon Convergence tolerance (default 0.001).
#' @return A one-row data frame with columns \code{AIC}, \code{BIC},
#'   \code{LogLik}, \code{n_comp}, \code{mu} (list), \code{sd} (list), and
#'   \code{lambda} (list), ordered by increasing mean.
GMM_2 <- function(x,
                  iterations = 10,
                  nm_k       = 2,
                  nm_fast    = TRUE,
                  nm_maxit   = 10000,
                  nm_epsilon = 0.001) {

  x <- subset(x, !is.na(log_value) & is.finite(log_value))

  normMix     <- NA
  infloop     <- 0
  threshold_1 <- 1
  threshold_2 <- 0
  lambda1     <- 0.05
  lambda2     <- 0.001

  while ((threshold_1 > threshold_2) | (lambda2 < 0.1) | (lambda1 < 0.1)) {

    normMix <- tryCatch(
      normalmixEM(
        x$log_value,
        k       = nm_k,
        fast    = nm_fast,
        maxit   = nm_maxit,
        epsilon = nm_epsilon,
        verb    = FALSE,
        arbmean = TRUE
      ),
      error = function(e) print("failed")
    )

    if (normMix != "failed") {
      mean_1  <- min(normMix$mu)
      mean_2  <- max(normMix$mu)
      lambda1 <- normMix$lambda[which.min(normMix$mu)]
      lambda2 <- normMix$lambda[which.max(normMix$mu)]
      st1     <- normMix$sigma[which.min(normMix$mu)]
      st2     <- normMix$sigma[which.max(normMix$mu)]

      # Separation check: lower mean + 1 SD vs upper mean
      threshold_1 <- mean_1 + normMix$sigma[which.min(normMix$mu)]
      threshold_2 <- mean_2

      x$AIC    <- mix_AIC(normMix)
      x$BIC    <- mix_BIC(normMix)
      x$LogLik <- normMix$loglik

      cat(
        "t1:\t", threshold_1, "t2:\t", threshold_2,
        "m1:\t", mean_1,      "m2:\t", mean_2,
        "s1:\t", st1,         "s2:\t", st2,
        "l1:\t", lambda1,     "l2:\t", lambda2,
        "infloop:\t", infloop, "\n"
      )
    }

    infloop <- infloop + 1
    if (infloop > iterations) {
      stop("no passing filter GMM")
    }
  }

  x$AIC    <- mix_AIC(normMix, mixture = TRUE)
  x$BIC    <- mix_BIC(normMix, mixture = TRUE)
  x$LogLik <- normMix$loglik
  x$n_comp <- 2

  ordering  <- order(normMix$mu)
  x$mu     <- list(normMix$mu[ordering])
  x$sd     <- list(normMix$sigma[ordering])
  x$lambda <- list(normMix$lambda[ordering])

  return(unique(x[, grep("AIC|BIC|LogLik|n_comp|mu|sd|lambda", colnames(x))]))
}

# --- Mixture Evaluation ------------------------------------------------------

#' Compute mixture information criteria for all genes
#'
#' For each gene (column) in the expression matrix, fits a one-component and a
#' two-component GMM to the log2-transformed values and returns AIC / BIC /
#' log-likelihood for both fits.
#'
#' @param data          A numeric matrix (genes x cells) of expression values.
#' @param normalization Character label for normalisation (default \code{"TPM"},
#'   currently unused but kept for interface compatibility).
#' @param nc            Number of cores for \code{mclapply} when
#'   \code{set.cores = "manual"} (default 2).
#' @param set.cores     Either \code{"manual"} (use \code{nc}) or
#'   \code{"auto"} (detect all cores).
#' @param ne_value      Not currently used; reserved (default 0.01).
#' @return A data frame with one row per gene per model, containing
#'   \code{AIC}, \code{BIC}, \code{LogLik}, \code{n_comp}, \code{mu},
#'   \code{sd}, \code{lambda}, and \code{sampleID}.
mixture_information_criteria_for_eval <- function(data,
                                                  normalization = "TPM",
                                                  nc = 2,
                                                  set.cores = "manual",
                                                  ne_value = 0.01) {

  lm <- lapply_pb(seq_len(ncol(data)), function(i) {
    cbind.data.frame(
      "geneID"    = rownames(data),
      "log_value" = log2(data[, i])
    )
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

# --- Preprocessing & Model Selection -----------------------------------------

#' Run bootstrapped GMM preprocessing and model selection
#'
#' Reads an expression matrix from disk, optionally filters low counts, then
#' performs \code{nboot} rounds of GMM fitting (1- and 2-component) for every
#' gene.
#' The best-fitting model per gene is selected via BIC across bootstraps.
#'
#' @param FILENAME   Path to an RDS file containing a genes-by-cells data frame.
#'   An optional \code{ensembl_gene_id} column is automatically removed.
#' @param OUTDIR     Root output directory; results are saved in a
#'   \code{preprocessing/} sub-folder.
#' @param NCORES     Number of cores for parallel GMM fitting.
#' @param nboot      Number of bootstrap iterations.
#' @param use_filter Logical; if \code{TRUE}, values below \code{filter_thr}
#'   are set to zero (default \code{FALSE}).
#' @param filter_thr Numeric threshold used when \code{use_filter = TRUE}
#'   (default 1).
#' @return Called for side effects (writes RDS files). Invisibly returns
#'   \code{NULL}.
preprocessingModelSelection <- function(FILENAME,
                                        OUTDIR,
                                        NCORES,
                                        nboot,
                                        use_filter = FALSE,
                                        filter_thr = 1) {

  OUTDIR_DATASET <- paste0(OUTDIR, "/preprocessing")
  if (!dir.exists(OUTDIR_DATASET)) dir.create(OUTDIR_DATASET, recursive = TRUE)

  data <- readRDS(file = FILENAME)
  data <- data[, !names(data) == "ensembl_gene_id"]

  if (use_filter) {
    message(" -- filtering, threshold = ", filter_thr)
    data[data < filter_thr] <- 0
  }

  m <- Matrix(as.matrix(data), sparse = TRUE)
  if (!dir.exists(OUTDIR_DATASET)) dir.create(OUTDIR_DATASET, recursive = TRUE)

  # Bootstrapping GMM fits
  mm.gwc <- list()
  for (i in seq_len(nboot)) {
    print(i)
    mm.gwc[[i]] <- cbind.data.frame(
      type = "GWC",
      mixture_information_criteria_for_eval(m, nc = NCORES)
    )
    mm.gwc[[i]]$boot <- i

    saveRDS(mm.gwc[[i]],
            file = paste0(OUTDIR_DATASET, "/test_comp_boot_", i, ".rds"))
  }

  # Aggregate results and select best model per gene
  DF <- rbind.data.frame()
  for (data_i in mm.gwc) {
    df_means   <- ldply(data_i$mu, function(c) rbind(c))
    df_sds     <- ldply(data_i$sd, function(c) rbind(c))
    df_lambdas <- ldply(data_i$lambda, function(c) rbind(c))

    df <- cbind(data_i[, c("BIC", "sampleID", "n_comp", "boot")],
                df_means, df_sds, df_lambdas)

    DF <- rbind.data.frame(DF, df)
  }

  colnames(DF)[5:10] <- c("m1", "m2", "s1", "s2", "l1", "l2")

  # Filtering criteria for valid 2-component fits
  DF$th1       <- DF$m1 + DF$s1
  DF$pass_fit2 <- ifelse(
    DF$n_comp == 2 & DF$th1 < DF$m2 & DF$l1 > 0.1 & DF$l2 > 0.1,
    TRUE, FALSE
  )
  DF$selection <- TRUE
  DF[which(DF$pass_fit2 == FALSE & DF$n_comp == 2), "selection"] <- FALSE

  saveRDS(DF, file = paste0(OUTDIR_DATASET, "/DF_allParameters_boot", nboot, ".rds"))

  # Select best model per gene based on BIC
  res_BIC <- subset(DF, selection == TRUE) %>%
    dplyr::group_by(boot, sampleID) %>%
    dplyr::slice_min(BIC)
  res_BIC <- as.data.frame(res_BIC)

  res_BIC <- res_BIC %>%
    dplyr::group_by(sampleID) %>%
    dplyr::mutate(mfs_model = names(which.max(table(n_comp))))

  selection <- res_BIC %>%
    dplyr::group_by(sampleID) %>%
    dplyr::slice_min(BIC) %>%
    dplyr::slice(1)

  saveRDS(selection,
          file = paste0(OUTDIR_DATASET, "/ParameterSuggestions_boot", nboot, ".rds"))
}

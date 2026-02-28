# =============================================================================
# scGSECA Bimodal Configuration
# =============================================================================
#
# Two-component Gaussian Mixture Model (GMM) functions for gene expression
# discretization in the scGSECA pipeline. Fits a bimodal mixture to per-sample
# expression distributions and assigns genes to expression classes (NE, LE, ME,
# HE1-HE4) based on posterior probabilities.
#
# Dependencies: mixtools, plyr, parallel (Unix) or snowfall (Windows)
# =============================================================================


# --- GMM Fitting ---

#' Fit a two-component Gaussian Mixture Model via EM
#'
#' Iteratively fits a two-component normal mixture to the log-transformed
#' expression values until the components are well-separated (the upper bound
#' of component 1 is below the mean of component 2) and both mixing
#' proportions exceed 0.1.
#'
#' @param x A data.frame with at least a \code{log_value} column. Rows with
#'   \code{NA} or non-finite values are set aside and re-attached with
#'   \code{NA} posteriors.
#' @param my_perc A named numeric vector with elements \code{m1} and \code{m2}
#'   used as initial means for the EM algorithm.
#' @param iterations Maximum number of EM restarts before giving up
#'   (default 100).
#' @param nm_k Number of mixture components (default 2).
#' @param nm_fast Logical; use the fast EM variant in
#'   \code{mixtools::normalmixEM} (default \code{TRUE}).
#' @param nm_maxit Maximum EM iterations per restart (default 10000).
#' @param nm_epsilon Convergence tolerance for the EM (default 0.001).
#'
#' @return A data.frame containing the original columns plus posterior
#'   probabilities (\code{comp.1}, \code{comp.2}), component means
#'   (\code{mean1}, \code{mean2}), standard deviations (\code{st1},
#'   \code{st2}), and mixing proportions (\code{lambda1}, \code{lambda2}).
GMM_posterior_bimodals <- function(x,
                                   my_perc,
                                   iterations = 100,
                                   nm_k = 2,
                                   nm_fast = TRUE,
                                   nm_maxit = 10000,
                                   nm_epsilon = 0.001) {

  my_perc <- my_perc[c("m1", "m2")]

  na <- subset(x, is.na(log_value) | !is.finite(log_value))
  x  <- subset(x, !is.na(log_value) & is.finite(log_value))

  # Initialise internal variables
  normMix     <- NA
  infloop     <- 0
  threshold_1 <- 1
  threshold_2 <- 0
  mean_1      <- 5
  mean_2      <- 10
  lambda1     <- 0
  lambda2     <- 0
  st1         <- 1
  st2         <- 0

  set.seed(51294)

  # Iterate until components are separated and both lambdas are large enough
  while ((threshold_1 > threshold_2) | (lambda2 < 0.1) | (lambda1 < 0.1)) {

    normMix <- normalmixEM(x$log_value,
                           mu      = as.numeric(my_perc),
                           k       = nm_k,
                           fast    = nm_fast,
                           maxit   = nm_maxit,
                           epsilon = nm_epsilon)
    normMix$Mu <- unlist(normMix$mu)

    # Sort components by ascending mean
    OR <- order(as.numeric(normMix$Mu))
    normMix$Mu <- normMix$Mu[OR]
    mean_1 <- normMix$Mu[1]
    mean_2 <- normMix$Mu[2]

    normMix$lambda <- normMix$lambda[OR]
    lambda1 <- normMix$lambda[1]
    lambda2 <- normMix$lambda[2]

    normMix$sigma <- normMix$sigma[OR]
    st1 <- normMix$sigma[1]
    st2 <- normMix$sigma[2]

    normMix$posterior <- normMix$posterior[, OR]
    colnames(normMix$posterior) <- c("comp.1", "comp.2")

    # Separation check: mean1 + sigma2 should be below mean2
    threshold_1 <- as.numeric(mean_1) + as.numeric(st2)
    threshold_2 <- mean_2

    infloop <- infloop + 1

    cat("t1:\t", threshold_1, "t2:\t", threshold_2,
        "m1:\t", mean_1, "m2:\t", mean_2,
        "s1:\t", st1, "s2:\t", st2,
        "l1:\t", lambda1, "l2:\t", lambda2,
        "infloop:\t", infloop, "\n")

    if (infloop > iterations) {
      break
    }
  }

  # Attach posterior probabilities to data

  na$comp.1 <- NA
  na$comp.2 <- NA
  x$comp.1  <- normMix$posterior[, 1]
  x$comp.2  <- normMix$posterior[, 2]

  x <- as.data.frame(rbind(x, na))
  x <- unrowname(x)

  # Attach mixture model parameters
  x$mean1   <- normMix$Mu[1]
  x$mean2   <- normMix$Mu[2]
  x$st1     <- normMix$sigma[1]
  x$st2     <- normMix$sigma[2]
  x$lambda1 <- normMix$lambda[1]
  x$lambda2 <- normMix$lambda[2]

  return(x)
}


# --- Expression Class Assignment ---

#' Assign genes to expression classes using GMM posteriors
#'
#' Labels each gene as NE (not expressed), LE (low expression), ME (medium
#' expression), or HE (high expression) based on the posterior probabilities
#' of the two-component GMM. Genes with posterior >= \code{posterior_cutoff}
#' for component 1 are LE; for component 2 are HE. Genes below \code{mean1}
#' are forced to LE and genes above \code{mean2} are forced to HE. Missing
#' values are labelled NE when \code{ne = TRUE}.
#'
#' @param x A data.frame produced by \code{GMM_posterior_bimodals}, containing
#'   columns \code{log_value}, \code{comp.1}, \code{comp.2}, \code{mean1},
#'   and \code{mean2}.
#' @param ne Logical; whether to assign \code{NA} values to the NE class
#'   (default \code{TRUE}).
#' @param posterior_cutoff Probability threshold for class assignment
#'   (default 0.8).
#'
#' @return The input data.frame with an added \code{expr_class} column.
assignToComp2 <- function(x, ne = TRUE, posterior_cutoff = 0.8) {

  message(paste0("posterior_cutoff = ", posterior_cutoff))
  x$expr_class <- "ME"

  if (ne) {
    i.na <- which(is.na(x$log_value))
    if (length(i.na) > 0) x$expr_class[i.na] <- "NE"
  }

  x$expr_class[which(x$comp.1 >= posterior_cutoff)] <- "LE"
  x$expr_class[which(x$comp.2 >= posterior_cutoff)] <- "HE"

  x$expr_class[which(x$log_value < x$mean1)] <- "LE"
  x$expr_class[which(x$log_value > x$mean2)] <- "HE"

  return(x)
}


# --- Expression Class Strategies ---

#' Dispatch expression class assignment by strategy name
#'
#' Looks up a class-assignment function whose name contains \code{nClass} in
#' the global environment and applies it.
#'
#' @param x A data.frame produced by \code{GMM_posterior_bimodals}.
#' @param posterior_cutoff Probability threshold forwarded to the strategy
#'   function (default 0.8).
#' @param nClass Name fragment used to select the strategy function
#'   (default \code{"Class7_bimodals"}).
#'
#' @return The data.frame with an \code{expr_class} factor column.
set_expression_class_on_posterior2 <- function(x,
                                               posterior_cutoff = 0.8,
                                               nClass = "Class7_bimodals") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


#' Define 7 expression classes from the bimodal GMM
#'
#' Assigns genes to one of seven ordered classes: NE, LE, ME, HE1, HE2, HE3,
#' HE4.
#' The HE class is subdivided into quartiles of the high-expression
#' distribution.
#'
#' @param x A data.frame produced by \code{GMM_posterior_bimodals}.
#' @param ... Additional arguments passed to \code{assignToComp2}
#'   (e.g. \code{posterior_cutoff}).
#'
#' @return The data.frame with \code{expr_class} as a 7-level factor.
setExpressionClass7_bimodals <- function(x, ...) {

  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp2(x, ne = TRUE, ...)

  qt <- quantile(subset(x, expr_class == "HE")$log_value)

  x$expr_class[which(x$expr_class == "HE" & x$log_value <= qt["25%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "HE" & x$log_value >= qt["25%"] & x$log_value <= qt["50%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "HE" & x$log_value >= qt["50%"] & x$log_value <= qt["75%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "HE" & x$log_value >= qt["75%"])] <- "HE4"

  x$expr_class <- factor(x$expr_class,
                          levels = c("NE", "LE", "ME", "HE1", "HE2", "HE3", "HE4"))

  return(x)
}


# --- Pipeline Entry Point ---

#' Fit bimodal GMM and assign expression classes across samples
#'
#' Main entry point for the bimodal discretisation pipeline. For each sample
#' the function: (1) log2-transforms expression values above \code{ne_value},
#' (2) fits a two-component GMM via \code{GMM_posterior_bimodals}, and
#' (3) assigns expression classes with the chosen strategy.
#' Parallelisation uses \code{mcmapply} on Unix and \code{snowfall} on
#' Windows.
#'
#' @param rna A data.frame with columns \code{SampleID}, \code{type},
#'   \code{geneID}, and \code{value}.
#' @param sugg.list A named list of initial-mean vectors (one per sample),
#'   each containing at least \code{m1} and \code{m2}.
#' @param ne_value Expression threshold below which a gene is considered not
#'   expressed (default 0.0).
#' @param nClass Strategy name for expression class assignment
#'   (default \code{"Class7_bimodals"}).
#' @param ncor Number of parallel cores (default 2).
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{expr_class}{A list of data.frames (one per sample) with
#'       expression class assignments.}
#'     \item{mixture_model}{A data.frame of per-sample GMM parameters
#'       (means, sigmas, lambdas).}
#'   }
get_mixture_expr_class_bimodals <- function(rna,
                                            sugg.list,
                                            ne_value = 0.0,
                                            nClass = "Class7_bimodals",
                                            ncor = 2) {

  message(" === FMM and DD === \n",
          "[*] NE threshold: ",                 ne_value, "\n",
          "[*] Number of Expression Classes: ", nClass,   "\n",
          " -- Parallelizing ",                 ncor,     " cores ...")

  samples <- unique(rna[, c("SampleID", "type")])
  samples <- unrowname(samples)
  rna <- rna[, c("SampleID", "geneID", "value")]

  # Log2-transform values above the NE threshold
  rna$log_value <- NA
  rna$log_value[which(rna$value > ne_value)] <- log2(rna$value[which(rna$value > ne_value)])

  message("[*] FMM Getting thresholds ...")

  l <- dlply(rna[, c("SampleID", "geneID", "log_value")], ~SampleID,
             function(x) x[, c("geneID", "log_value")])

  # --- Parallel GMM fitting (platform-dependent) ---
  if (.Platform$OS.type == "unix") {
    l <- mcmapply(function(x, y) {
      tryCatch(GMM_posterior_bimodals(x, y), error = function(x) return(NA))
    },
    mc.silent = TRUE, mc.cores = ncor, x = l, y = sugg.list, SIMPLIFY = FALSE)
  } else {
    # Windows: use snowfall for parallelisation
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

  # Remove samples where fitting failed
  n_na <- length(which(is.na(l)))
  if (n_na != 0) {
    warning(paste0(" -- Excluding ", n_na, " samples not fitted by the mixture"))
    nm <- names(which(is.na(l)))
    print(paste0("-- Excluded sample: ", nm))
    l[which(is.na(l))] <- NULL
    samples <- samples[!samples[, "SampleID"] %in% nm, ]
  }

  # Collect per-sample mixture model statistics
  stats <- lapply(l, function(x) x[1, c("mean1", "mean2", "st1", "st2", "lambda1", "lambda2")])
  stats <- do.call(rbind, stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID), ])
  stats <- unrowname(stats)

  # Assign expression classes using posterior probabilities
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[, !colnames(x) %in% c("st1", "st2", "lambda1", "lambda2")])
  l <- suppressMessages(lapply_pb(l, set_expression_class_on_posterior2,
                                  posterior_cutoff = 0.8, nClass = nClass))

  return(list("expr_class"    = l,
              "mixture_model" = stats))
}

# =============================================================================
# scGSECA Unimodal Configuration
# =============================================================================
#
# Functions to fit a single-component (unimodal) Gaussian model to gene
# expression distributions and define expression classes. This is the
# simplified alternative to the bimodal mixture model approach: instead of
# fitting a two-component GMM, it fits a single normal distribution via
# maximum likelihood (MASS::fitdistr) and partitions genes into expression
# classes using quantile-based boundaries.
#
# Functions:
#   GMM_posterior_gaussian()            - Fit unimodal normal distribution
#   assignToComp1()                     - Assign genes to expression classes
#   set_expression_class_on_posterior2() - Dispatch to class-setting function
#   setExpressionClass7_gaussian()      - Define 7 expression classes
#   get_mixture_expr_class_gaussian()   - Main pipeline entry point
#
# Dependencies:
#   MASS, plyr, parallel (Unix) or snowfall (Windows)
#
# Usage:
#   source("Scripts/R/scGSECA_unimodal_config.R")
#
# =============================================================================


# --- Unimodal Distribution Fitting ------------------------------------------

#' Fit a unimodal Gaussian distribution to log-expression values
#'
#' Fits a single normal distribution to the finite, non-NA log-expression
#' values in \code{x} using \code{MASS::fitdistr}. Returns the input data
#' frame augmented with the fitted parameters (mean, sd, mixing weight = 1)
#' and a posterior column (trivially equal to 1 for all observations).
#'
#' @param x          Data frame with at least a \code{log_value} column.
#' @param iterations Maximum number of iterations (kept for interface
#'                   compatibility with the bimodal version; not used in
#'                   the unimodal fit).
#' @param nm_k       Number of components (fixed at 2 for interface
#'                   compatibility; unused).
#' @param nm_fast    Logical; passed through for interface compatibility.
#' @param nm_maxit   Maximum iterations for the optimiser (unused here).
#' @param nm_epsilon Convergence tolerance (unused here).
#'
#' @return Data frame \code{x} with added columns: \code{comp.1} (posterior,
#'         always 1), \code{mean1}, \code{st1}, \code{lambda1}.
GMM_posterior_gaussian <- function(x,
                                   iterations = 100,
                                   nm_k       = 2,
                                   nm_fast    = TRUE,
                                   nm_maxit   = 10000,
                                   nm_epsilon = 0.001) {

  # Separate NA / non-finite observations

  na <- subset(x, is.na(log_value) | !is.finite(log_value))
  x  <- subset(x, !is.na(log_value) & is.finite(log_value))

  # Initialise internal variables
  normMix <- NA
  infloop <- 0
  mean_1  <- 5

  set.seed(51294)

  # Fit a single normal distribution via maximum likelihood
  normMix <- fitdistr(na.omit(x$log_value), "normal")

  mean_1  <- normMix$estimate[1]
  lambda1 <- 1
  st1     <- normMix$estimate[2]

  # Posterior is trivially 1 for a unimodal model
  posterior <- 1

  infloop <- infloop + 1

  cat("m1:\t",  mean_1,
      "s1:\t",  st1,
      "l1:\t",  lambda1,
      "infloop:\t", infloop, "\n")

  if (infloop > iterations) {
    break
  }

  # Append posterior column to NA and non-NA subsets, then recombine
  na$comp.1 <- NA
  x$comp.1  <- posterior

  x <- as.data.frame(rbind(x, na))
  x <- unrowname(x)

  # Store fitted parameters as columns for downstream use
  x$mean1   <- mean_1
  x$st1     <- st1
  x$lambda1 <- lambda1

  return(x)
}


# --- Expression Class Assignment --------------------------------------------

#' Assign genes to a baseline expression class (unimodal)
#'
#' All expressed genes are assigned to the "ME" (medium expression) class.
#' Genes with \code{NA} log-expression values are labelled "NE" (not
#' expressed) when \code{ne = TRUE}.
#'
#' @param x                Data frame with a \code{log_value} column.
#' @param ne               Logical; if \code{TRUE}, tag NA values as "NE".
#' @param posterior_cutoff  Posterior probability threshold (kept for
#'                          interface compatibility; unused in unimodal).
#'
#' @return Data frame \code{x} with an added \code{expr_class} column.
assignToComp1 <- function(x, ne = TRUE, posterior_cutoff = 0.8) {

  # Assign genes to one of the expression classes using the posterior
  # probabilities of the model
  message(paste0("posterior_cutoff = ", posterior_cutoff))
  x$expr_class <- "ME"

  if (ne) {
    i.na <- which(is.na(x$log_value))
    if (length(i.na) > 0) x$expr_class[i.na] <- "NE"
  }

  return(x)
}


# --- Expression Class Dispatch -----------------------------------------------

#' Dispatch to the appropriate class-setting function
#'
#' Looks up a function whose name matches \code{nClass} in the global
#' environment and applies it to \code{x}.
#'
#' @param x                Data frame of expression data with fitted model
#'                         parameters.
#' @param posterior_cutoff  Posterior probability cutoff passed to the
#'                         class-setting function.
#' @param nClass           Character string used to grep-match the target
#'                         function name (e.g. \code{"Class7_gaussian"}).
#'
#' @return Data frame with an \code{expr_class} factor column.
set_expression_class_on_posterior2 <- function(x,
                                               posterior_cutoff = 0.8,
                                               nClass = "Class7_gaussian") {
  setFunc <- get(grep(nClass, ls(pos = 1), value = TRUE))
  x <- setFunc(x, posterior_cutoff)
  return(x)
}


# --- Seven Expression Classes (Gaussian) -------------------------------------

#' Define 7 expression classes based on quantiles of the unimodal fit
#'
#' Starting from the baseline assignment by \code{assignToComp1}, genes
#' labelled "ME" are further split into six quantile-based bins:
#' LE, ME, HE1, HE2, HE3, HE4 (plus NE for unexpressed genes).
#'
#' @param x   Data frame with \code{log_value} and model parameter columns.
#' @param ... Additional arguments passed to \code{assignToComp1} (e.g.
#'            \code{posterior_cutoff}).
#'
#' @return Data frame with \code{expr_class} as an ordered factor with
#'         levels: NE, LE, ME, HE1, HE2, HE3, HE4.
setExpressionClass7_gaussian <- function(x, ...) {

  message(" -- # 7 classes (NE, LE, ME, HE1, HE2, HE3, HE4)")
  x <- assignToComp1(x, ne = TRUE, ...)

  # Compute quantile boundaries over expressed (ME) genes
  qt <- quantile(subset(x, expr_class == "ME")$log_value, seq(0, 1, 0.16))

  x$expr_class[which(x$expr_class == "ME" & x$log_value >= qt["0%"]  & x$log_value < qt["16%"])] <- "LE"
  x$expr_class[which(x$expr_class == "ME" & x$log_value >= qt["16%"] & x$log_value < qt["32%"])] <- "ME"
  x$expr_class[which(x$expr_class == "ME" & x$log_value >= qt["32%"] & x$log_value < qt["48%"])] <- "HE1"
  x$expr_class[which(x$expr_class == "ME" & x$log_value >= qt["48%"] & x$log_value < qt["64%"])] <- "HE2"
  x$expr_class[which(x$expr_class == "ME" & x$log_value >= qt["64%"] & x$log_value < qt["80%"])] <- "HE3"
  x$expr_class[which(x$expr_class == "ME" & x$log_value >= qt["80%"])] <- "HE4"

  x$expr_class <- factor(x$expr_class,
                          levels = c("NE", "LE", "ME", "HE1", "HE2", "HE3", "HE4"))

  return(x)
}


# --- Main Pipeline Entry Point -----------------------------------------------

#' Fit unimodal distributions and assign expression classes per sample
#'
#' For each sample in the input RNA data, fits a single Gaussian distribution
#' to the log2-transformed expression values, then discretises genes into
#' expression classes. Computation is parallelised across samples using
#' \code{mcmapply} on Unix or \code{snowfall} on Windows.
#'
#' @param rna       Data frame with columns \code{SampleID}, \code{type},
#'                  \code{geneID}, and \code{value} (raw expression).
#' @param ne_value  Numeric threshold below which expression is considered
#'                  absent (default 0.0).
#' @param nClass    Name pattern for the class-setting function
#'                  (default \code{"Class7_gaussian"}).
#' @param ncor      Number of parallel cores to use (default 2).
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{expr_class}{Named list of data frames (one per sample) with
#'           gene-level expression classes.}
#'     \item{mixture_model}{Data frame of fitted model statistics per
#'           sample (mean, sd, lambda).}
#'   }
get_mixture_expr_class_gaussian <- function(rna,
                                            ne_value = 0.0,
                                            nClass   = "Class7_gaussian",
                                            ncor     = 2) {

  message(" === FMM and DD === \n",
          "[*] NE threshold: ",                 ne_value, "\n",
          "[*] Number of Expression Classes: ", nClass,   "\n",
          " -- Parallelizing ",                 ncor,     " cores ...")

  samples <- unique(rna[, c("SampleID", "type")])
  samples <- unrowname(samples)
  rna     <- rna[, c("SampleID", "geneID", "value")]

  # Log2-transform expression values above NE threshold
  rna$log_value <- NA
  rna$log_value[which(rna$value > ne_value)] <- log2(rna$value[which(rna$value > ne_value)])

  message("[*] FMM Getting thresholds ...")

  l <- dlply(rna[, c("SampleID", "geneID", "log_value")], ~SampleID,
             function(x) x[, c("geneID", "log_value")])

  # --- Parallel fitting per sample ---
  if (.Platform$OS.type == "unix") {
    # Unix-like architectures: use mcmapply
    l <- mcmapply(function(x) {
      tryCatch(GMM_posterior_gaussian(x), error = function(x) return(NA))
    },
    mc.silent = TRUE, mc.cores = ncor, x = l, SIMPLIFY = FALSE)
  } else {
    # Windows: use snowfall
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

  # Remove samples where the fit failed
  n_na <- length(which(is.na(l)))
  if (n_na != 0) {
    warning(paste0(" -- Excluding ", n_na, " samples not fitted by the mixture"))
    nm <- names(which(is.na(l)))
    l[which(is.na(l))] <- NULL
    samples <- samples[!samples[, "SampleID"] %in% nm, ]
  }

  # Collect per-sample model statistics
  stats <- lapply(l, function(x) x[1, c("mean1", "st1", "lambda1")])
  stats <- do.call(rbind, stats)
  stats <- cbind(samples, stats[match(rownames(stats), samples$SampleID), ])
  stats <- unrowname(stats)

  # Assign expression classes
  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) x[, !colnames(x) %in% c("st1", "lambda1")])
  l <- suppressMessages(lapply_pb(l, set_expression_class_on_posterior2,
                                  posterior_cutoff = 0.8, nClass = nClass))

  return(list("expr_class"    = l,
              "mixture_model" = stats))
}

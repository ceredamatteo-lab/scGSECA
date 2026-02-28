# =============================================================================
# Title:       Generate simulated scRNA-seq data with differentially expressed
#              genes
# Description: Creates synthetic gene sets with controlled proportions of
#              differentially expressed genes (DEGs) and applies fold-change
#              perturbations to simulated count matrices. Used for benchmarking
#              gene set enrichment methods under known ground truth.
# Usage:       Source config.simulated_counts.R first, then call generateGS()
#              to create gene sets, followed by generateCounts() to apply
#              fold-change perturbations.
# Dependencies: config.simulated_counts.R (defines check_this_shit() and
#               utility functions)
# =============================================================================

# --- Configuration -----------------------------------------------------------

# Source the simulation configuration file (defines helper functions).
# Update this path to point to your local copy of config.simulated_counts.R.
# source("path/to/config.simulated_counts.R")

set.seed(51294)

# --- Generate Gene Sets ------------------------------------------------------

#' Generate gene sets with a controlled proportion of DEGs
#'
#' Creates N_GS gene sets of size P. A fraction beta of them contain truly
#' differentially expressed genes, with a fraction gamma of each set being DEG.
#' The remaining gene sets contain only control (non-DE) genes.
#'
#' @param totg  Character vector of all gene identifiers in the dataset.
#' @param beta  Numeric in [0,1]; proportion of gene sets containing DEGs.
#' @param gamma Numeric in [0,1]; proportion of genes within a DE gene set
#'   that are differentially expressed.
#' @param P     Integer; gene set size (number of genes per set).
#' @param odir  Character; output directory for saving gene set lists and
#'   DE/control gene assignments.
#' @param N_GS  Integer; total number of gene sets to generate (default: 100).
#' @return Invisibly returns NULL. Saves gene set list and gene assignments
#'   to odir.
generateGS <- function(totg,
                        beta,
                        gamma,
                        P,
                        odir,
                        N_GS = 100) {

  message("[*] Get max combination")

  max_n_DE_genes <- floor((beta * N_GS) * (gamma * P))

  DE <- sample(totg, max_n_DE_genes, replace = FALSE)
  CNTR <- setdiff(totg, DE)

  originalDE <- DE

  save(DE, CNTR,
       file = paste0(odir, "/genes.beta_", beta,
                     "_gamma_", gamma, "_p_", P, ".",
                     format(Sys.time(), "%Y%m%d"), ".Rdata"))

  pl <- vector("list", N_GS)

  n_DE_GS <- floor(N_GS * beta)
  n_DE_genes <- floor(P * gamma)
  n_cnrt_genes <- P - n_DE_genes

  cat("# DE GeneSets =\t", n_DE_GS,
      "\n# DE genes =\t", n_DE_genes,
      "\n# CNTR genes =\t", n_cnrt_genes, "\n")

  # Fill DE gene sets
  for (i in 1:n_DE_GS) {
    pl[[i]] <- c(
      sample(DE, n_DE_genes, replace = FALSE),
      sample(CNTR, n_cnrt_genes, replace = FALSE)
    )
    DE <- setdiff(DE, pl[[i]][1:n_DE_genes])
  }

  # Fill control gene sets
  for (i in (n_DE_GS + 1):N_GS) {
    pl[[i]] <- sample(CNTR, P, replace = FALSE)
  }

  check <- check_this_shit(pl, n_DE_GS, n_DE_genes, P)
  saveRDS(pl, file = paste0(odir, "/pl.sim_", P, ".rds"))
}

# --- Generate Counts with Fold-Change Perturbation ---------------------------

#' Apply fold-change perturbation to simulated count matrix
#'
#' Takes a TPM matrix and applies multiplicative fold-change noise to the DE
#' genes identified by the gene set list, splitting samples into cases and
#' controls.
#'
#' @param y         Data.frame with the first column as gene identifiers and
#'   remaining columns as expression values (TPM).
#' @param beta      Numeric; proportion of gene sets with DEGs.
#' @param gamma     Numeric; proportion of DEGs within each DE gene set.
#' @param P         Integer; gene set size.
#' @param mean_FC   Numeric; mean fold-change applied to DE genes.
#' @param sd_FC     Numeric; standard deviation of fold-change noise
#'   (default: 0.1).
#' @param N_GS      Integer; total number of gene sets (default: 100).
#' @param idir      Character; input directory containing gene set lists
#'   (pl.sim_P.rds) and used as output directory for perturbed matrices.
#' @param proportion Numeric; ratio of controls to cases (default: 1, i.e.,
#'   balanced design).
#' @return Invisibly returns NULL. Saves the perturbed matrix as an RDS file
#'   in idir.
generateCounts <- function(y,
                           beta,
                           gamma,
                           P,
                           mean_FC,
                           sd_FC = 0.1,
                           N_GS = 100,
                           idir = "~/",
                           proportion = 1) {

  gene <- y[, 1]
  y[, 1] <- NULL

  N <- ncol(y)

  pl <- readRDS(paste0(idir, "/pl.sim_", P, ".rds"))

  n_cases <- floor(N / (1 + proportion))
  n_controls <- n_cases * proportion
  n_DE_GS <- floor(N_GS * beta)
  n_DE_genes <- floor(P * gamma)

  DE_genes <- unlist(lapply(pl[1:n_DE_GS], function(x) x[1:n_DE_genes]))

  # Split DE genes into two halves for bidirectional perturbation
  half_DE_genes <- floor(n_DE_genes / 2)
  DE_genes_first_half <- unlist(
    lapply(pl[1:n_DE_GS], function(x) x[1:half_DE_genes])
  )
  DE_genes_second_half <- setdiff(DE_genes, DE_genes_first_half)

  id_first_half <- which(rownames(y) %in% DE_genes_first_half)
  id_second_half <- which(rownames(y) %in% DE_genes_second_half)

  y_new <- y

  # Apply fold-change to first half (cases)
  set.seed(51294)
  fc_mask_first <- matrix(
    rnorm(n = length(id_first_half) * n_cases, mean = mean_FC, sd = sd_FC),
    length(id_first_half), n_cases
  )
  y_new[id_first_half, 1:n_cases] <- y_new[id_first_half, 1:n_cases] * fc_mask_first

  # Apply fold-change to second half (controls)
  set.seed(51294)
  fc_mask_second <- matrix(
    rnorm(n = length(id_second_half) * n_controls, mean = mean_FC, sd = sd_FC),
    length(id_second_half), n_controls
  )
  y_new[id_first_half, (n_cases + 1):ncol(y_new)] <- y_new[id_first_half, 1:n_cases] * fc_mask_second

  rownames(y_new) <- gene

  y_new <- cbind.data.frame(gene, y_new)
  colnames(y_new)[1] <- "ensembl_gene_id"

  saveRDS(y_new,
          file = paste0(idir, "/M_beta_", beta, "_gamma_", gamma,
                        "_p_", P, "_FC_", mean_FC, "_N_", N, ".rds"))
}

# --- Batch Simulation Runner -------------------------------------------------

#' Run generateCounts across a grid of simulation parameters
#'
#' Iterates over gene set sizes, beta, gamma, fold-change, and sample size
#' combinations. Useful for systematic benchmarking.
#'
#' @param matrix     Data.frame with gene IDs in the first column and
#'   expression values in remaining columns.
#' @param idir       Character; directory containing gene set lists and where
#'   simulated matrices will be saved.
#' @param gs_sizes   Integer vector; gene set sizes (default: c(25, 100)).
#' @param betas      Numeric vector; beta values (default: c(0.05, 0.25)).
#' @param gammas     Numeric vector; gamma values (default: c(0.25, 0.5)).
#' @param fold_changes Numeric vector; fold-change values
#'   (default: c(1.5, 2, 2.5, 3)).
#' @param sample_sizes Integer vector; number of samples
#'   (default: c(300, 1000, 3000)).
#' @return Invisibly returns NULL. Saves perturbed matrices to idir.
run_simulation_grid <- function(matrix,
                                idir,
                                gs_sizes = c(25, 100),
                                betas = c(0.05, 0.25),
                                gammas = c(0.25, 0.5),
                                fold_changes = c(1.5, 2, 2.5, 3),
                                sample_sizes = c(300, 1000, 3000)) {

  for (p in gs_sizes) {
    for (b in betas) {
      for (g in gammas) {
        for (fc in fold_changes) {
          for (n in sample_sizes) {
            cat("GS size = ", p,
                "\tbeta = ", b,
                "\tgamma = ", g,
                "\tFC = ", fc,
                "\tN samples = ", n, "\n")
            y <- matrix[, 1:(n + 1)]
            generateCounts(y, beta = b, gamma = g, P = p,
                           mean_FC = fc, idir = idir)
          }
        }
      }
    }
  }
}

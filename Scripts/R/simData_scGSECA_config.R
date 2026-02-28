# =============================================================================
# simData_scGSECA_config.R
#
# Generate synthetic single-cell count data based on a real dataset using
# SPARSim. This script provides functions to:
#   - Create differentially expressed gene (DEG) sets with controlled overlap
#   - Simulate two-condition scRNA-seq experiments with known ground truth
#   - Sweep over parameter grids (beta, gamma, gene set size, fold change)
#
# Part of the scGSECA (single-cell Gene Set Enrichment Class Analysis) project.
# =============================================================================

library(SPARSim)

# --- Helper: Check DEG Overlap Across Gene Sets ---

#' Check overlap of DE and control genes across gene sets
#'
#' Computes pairwise overlap matrices for DE-vs-DE, DE-vs-control, and
#' control-vs-control genes across all DE gene sets. Prints a diagnostic
#' summary and returns the three overlap matrices invisibly.
#'
#' @param pl       List of gene sets. The first \code{n_DE_GS} sets are DE
#'                 gene sets, where the first \code{n_DE_genes} elements are
#'                 the DE genes and the remainder are control genes.
#' @param n_DE_GS  Number of DE gene sets (leading entries in \code{pl}).
#' @param n_DE_genes Number of DE genes per gene set (leading entries in each
#'                 vector of \code{pl}).
#' @param P        Total gene set size (DE + control genes per set).
#'
#' @return A list of three lower-triangular matrices:
#'   \item{DE_DE}{Overlap counts between DE genes across DE gene sets.}
#'   \item{DE_CNTR}{Overlap counts between DE genes of one set and control
#'         genes of another.}
#'   \item{ALL_ALL}{Total overlap counts (DE + control) across DE gene sets.}
check_DEG <- function(pl, n_DE_GS, n_DE_genes, P) {

  m <- r <- t <- matrix(NA, n_DE_GS, n_DE_GS)

  for (i in 1:n_DE_GS) {
    for (j in 1:n_DE_GS) {
      m[i, j] <- length(intersect(pl[[i]][1:n_DE_genes],
                                   pl[[j]][1:n_DE_genes]))
      r[i, j] <- length(intersect(pl[[i]][1:n_DE_genes],
                                   pl[[j]][(n_DE_genes + 1):P]))
      t[i, j] <- length(intersect(pl[[i]],
                                   pl[[j]]))
    }
  }

  ut <- upper.tri(m, diag = TRUE)
  m[ut] <- NA
  r[ut] <- NA
  t[ut] <- NA

  cat("Any overlap between DE genes in DE gene sets?\n-->",
      any(m > 0, na.rm = TRUE), "\n")
  cat("Any overlap between DE & CNTR genes in DE gene sets?\n-->",
      any(r > 0, na.rm = TRUE), "\n")
  cat("Any overlap between CNTR genes?\n-->",
      any(t > 0, na.rm = TRUE), "\n")

  list(DE_DE = m, DE_CNTR = r, ALL_ALL = t)
}

# --- Generate DEG Sets ---

#' Generate differentially expressed gene sets
#'
#' Samples DE and control genes from the full gene universe (derived from
#' \code{cond_A_param$intensity} names) and assembles \code{N_GS = 1000} gene
#' sets. The first \code{floor(N_GS * beta)} sets are DE gene sets; the
#' remainder contain only control genes. DE genes are drawn without replacement
#' across gene sets so that no DE gene appears in more than one DE gene set.
#'
#' @param ngenes        Total number of genes (unused; gene universe is taken
#'                      from \code{cond_A_param}).
#' @param parameter_set A single row from the parameter grid with elements:
#'                      \code{beta} (fraction of DE gene sets),
#'                      \code{P} (gene set size),
#'                      \code{gamma} (fraction of DE genes per set),
#'                      \code{fc} (fold change, stored but not used here).
#' @param outdir        Output directory. Gene lists are saved as
#'                      \code{genes.Rdata} and gene set list as \code{pl.rds}.
#'
#' @return Called for side effects (saves files). Returns invisibly.
generate_DEG <- function(ngenes, parameter_set, outdir) {

  message("[*] Get max combination")

  attributes(parameter_set) <- NULL

  N_GS  <- 1000
  beta  <- parameter_set[[1]]
  P     <- parameter_set[[2]]
  gamma <- parameter_set[[3]]
  fc    <- parameter_set[[4]]

  totg <- names(cond_A_param$intensity)

  # Maximum number of DE genes needed across all DE gene sets
  max_n_DE_genes <- floor((beta * N_GS) * (gamma * P))

  DE   <- sample(totg, max_n_DE_genes, replace = FALSE)
  CNTR <- setdiff(totg, DE)

  print(intersect(DE, CNTR))

  originalDE <- DE

  save(DE, CNTR, file = paste0(outdir, "/genes.Rdata"))

  pl <- vector("list", N_GS)

  n_DE_GS      <- floor(N_GS * beta)
  n_DE_genes   <- floor(P * gamma)
  n_cnrt_genes <- P - n_DE_genes

  cat("# DE GeneSets =\t", n_DE_GS,
      "\n# DE genes =\t", n_DE_genes,
      "\n# CNTR genes =\t", n_cnrt_genes, "\n")

  # Assemble DE gene sets (DE genes drawn without replacement across sets)
  for (i in 1:n_DE_GS) {
    pl[[i]] <- c(sample(DE, n_DE_genes, replace = FALSE),
                 sample(CNTR, n_cnrt_genes, replace = FALSE))
    DE <- setdiff(DE, pl[[i]][1:n_DE_genes])
  }

  # Assemble control-only gene sets
  for (i in (n_DE_GS + 1):N_GS) {
    pl[[i]] <- sample(CNTR, P, replace = FALSE)
  }

  names(pl) <- c(paste0("DEGS", 1:n_DE_GS),
                  paste0("GS", (n_DE_GS + 1):N_GS))

  check <- check_DEG(pl, n_DE_GS, n_DE_genes, P)
  saveRDS(pl, file = paste0(outdir, "/pl.rds"))
}

# --- Main: Generate Simulated Data from a Real Dataset ---

#' Generate simulated scRNA-seq data from a real dataset
#'
#' For each combination of simulation parameters (number of cells, beta, gene
#' set size, gamma, fold change), this function:
#' \enumerate{
#'   \item Estimates SPARSim parameters from the real count / normalised data.
#'   \item Creates gene sets with a known DE / control partition.
#'   \item Simulates a two-condition experiment (cond_A vs cond_B) where
#'         cond_B has the specified fold-change uplift on DE genes.
#' }
#'
#' Each parameter combination is saved to a dedicated subdirectory under
#' \code{OUTDIR/simulations/}, e.g.
#' \code{beta0.25_gamma0.25_p100_fc4_n300}, containing:
#' \itemize{
#'   \item \code{simulated.data.rds} -- the simulated count matrix
#'   \item \code{genes.Rdata} -- DE and CNTR gene vectors
#'   \item \code{pl.rds} -- gene set list (names prefixed DEGS / GS)
#' }
#'
#' @param RAW_DATA_FILENAME  Path to the raw count CSV file (genes x cells,
#'                           with row names in the first column).
#' @param NORM_DATA_FILENAME Path to the normalised data RDS file (must contain
#'                           an \code{ensembl_gene_id} column).
#' @param OUTDIR             Root output directory.
#' @param NCELLS             Integer vector of total cell counts to simulate.
#' @param b                  Numeric vector: fraction of gene sets that are DE.
#' @param p                  Integer vector: gene set sizes.
#' @param g                  Numeric vector: fraction of DE genes per gene set.
#' @param fc                 Numeric vector: fold-change multipliers for DE
#'                           genes in condition B.
#'
#' @return Called for side effects (writes simulation results to disk).
generateDatafromRealDataset <- function(RAW_DATA_FILENAME,
                                        NORM_DATA_FILENAME,
                                        OUTDIR,
                                        NCELLS,
                                        b,
                                        p,
                                        g,
                                        fc) {

  # --- 1. Estimate SPARSim parameters from real data ---

  OUTDIR_DATASET <- paste0(OUTDIR, "/simulations")
  if (!dir.exists(OUTDIR_DATASET)) dir.create(OUTDIR_DATASET, recursive = TRUE)

  data <- read.csv(RAW_DATA_FILENAME, header = TRUE, row.names = 1)

  norm_data <- readRDS(file = NORM_DATA_FILENAME)

  data <- data[rownames(norm_data), ]
  rownames(data) <- norm_data$ensembl_gene_id
  data <- as.matrix(data)

  rownames(norm_data) <- norm_data$ensembl_gene_id
  norm_data <- norm_data[, !names(norm_data) == "ensembl_gene_id"]
  norm_data <- as.matrix(norm_data)

  for (n in NCELLS) {

    # Get column index for each experimental condition
    cond_A_column_index <- c(1:ncol(data))

    # Create conditions param
    conditions_A <- list(cond_A = cond_A_column_index)

    # Estimate SPARSim simulation parameters from the real count matrix
    SPARSim_sim_param <- SPARSim_estimate_parameter_from_data(
      raw_data   = data,
      norm_data  = norm_data,
      conditions = conditions_A
    )

    # --- 2. Prepare simulation parameters for condition A ---
    message("[*] STEP 1: Prepare simulation parameters for condition A")

    cond_A_param <- SPARSim_create_simulation_parameter(
      intensity      = SPARSim_sim_param[[1]]$intensity,
      variability    = SPARSim_sim_param[[1]]$variability,
      library_size   = sample(SPARSim_sim_param[[1]]$lib_size,
                              size = round(n / 2), replace = TRUE),
      condition_name = "cond_A"
    )

    totg <- names(cond_A_param$intensity)

    # --- 3. Load or create gene sets ---
    message("[*] STEP 2: Load or create gene sets")

    simulation_parameters <- expand.grid(b, p, g, fc)

    for (i in 1:nrow(simulation_parameters)) {

      parameter_set <- simulation_parameters[i, ]

      attributes(parameter_set) <- NULL

      N_GS  <- 1000
      beta  <- parameter_set[[1]]
      P     <- parameter_set[[2]]
      gamma <- parameter_set[[3]]
      fc    <- parameter_set[[4]]

      OUTDIR_simulation <- paste0(OUTDIR_DATASET,
                                   "/beta", beta,
                                   "_gamma", gamma,
                                   "_p", P,
                                   "_fc", fc,
                                   "_n", n)

      if (!dir.exists(OUTDIR_simulation)) {
        dir.create(OUTDIR_simulation, recursive = TRUE)
      }

      if (!file.exists(paste0(OUTDIR_simulation, "/genes.Rdata"))) {
        generate_DEG(ngenes, parameter_set, outdir = OUTDIR_simulation)
      }

      load(paste0(OUTDIR_simulation, "/genes.Rdata"))

      # Prepare fold-change multipliers
      fold_change_multiplier <- ifelse(totg %in% DE, yes = fc, no = 1)

      # --- 4. Create condition B parameters with DE fold changes ---
      message("[*] STEP 3: Create simulation parameter with DE genes for condition B")

      cond_B_param <- SPARSim_create_DE_genes_parameter(
        sim_param     = cond_A_param,
        fc_multiplier = fold_change_multiplier,
        N_cells       = round(n / 2),
        condition_name = "cond_B"
      )

      # --- 5. Run SPARSim simulation ---
      message("[*] STEP 4: Run simulation")

      SPARSim_param_with_DE <- list(cond_A = cond_A_param,
                                     cond_B = cond_B_param)

      SPARSim_result <- SPARSim_simulation(SPARSim_param_with_DE)

      saveRDS(SPARSim_result,
              paste0(OUTDIR_simulation, "/simulated.data.rds"))
    }
  }
}

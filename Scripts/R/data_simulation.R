# =============================================================================
# Data Simulation with scDesign2 and Controlled Differential Expression
# =============================================================================
#
# Functions and workflow for generating synthetic scRNA-seq data using
# scDesign2 with controlled differential expression for benchmarking scGSECA.
# Supports both standard simulations and dropout-augmented simulations.
#
# This file contains:
#   1. Helper functions (check_DEG, generate_DEG_popularity_UD)
#   2. Standard simulation pipeline (generateSimulationData_UD)
#   3. Dropout-augmented simulation pipeline (generateSimulationData_UD_drop)
#
# =============================================================================

library(scDesign2)

# =============================================================================
# Helper Functions
# =============================================================================

#' Check overlap between DE genes across gene sets
#'
#' Computes pairwise overlap matrices between: (a) DE genes in DE gene sets,
#' (b) DE genes and control genes, and (c) all genes in gene sets.
#'
#' @param pl A list of gene sets (vectors of gene IDs).
#' @param n_DE_GS Number of DE gene sets.
#' @param n_DE_genes Number of DE genes per gene set.
#' @param P Total gene set size.
#' @return A list of three overlap matrices (DE-DE, DE-CNTR, total).
check_DEG <- function(pl, n_DE_GS, n_DE_genes, P) {
  m <- r <- t <- matrix(NA, n_DE_GS, n_DE_GS)

  for (i in 1:n_DE_GS) {
    for (j in 1:n_DE_GS) {
      m[i, j] <- length(intersect(pl[[i]][1:n_DE_genes], pl[[j]][1:n_DE_genes]))
      r[i, j] <- length(intersect(pl[[i]][1:n_DE_genes], pl[[j]][(n_DE_genes + 1):P]))
      t[i, j] <- length(intersect(pl[[i]], pl[[j]]))
    }
  }

  ut <- upper.tri(m, diag = TRUE)
  m[ut] <- NA
  r[ut] <- NA
  t[ut] <- NA

  cat("Any overlap between DE genes in DE gene sets?\n-->", any(m > 0, na.rm = TRUE), "\n")
  cat("Any overlap between DE & CNTR genes in DE gene sets?\n-->", any(r > 0, na.rm = TRUE), "\n")
  cat("Any overlap between CNTR genes?\n-->", any(t > 0, na.rm = TRUE), "\n")
  list(m, r, t)
}

#' Generate DE gene sets with up/down-regulated genes based on gene popularity
#'
#' Creates gene sets with controlled numbers of DE (up- and down-regulated)
#' and control genes, sampling from a gene ranking by popularity.
#'
#' @param parameter_set A list/vector with elements: beta, P, gamma.
#' @param outdir Output directory to save gene sets and gene lists.
#' @param ranking A data frame with a 'gene' column, ordered by popularity.
generate_DEG_popularity_UD <- function(parameter_set, outdir, ranking) {
  message("[*] Get max combination")

  attributes(parameter_set) <- NULL

  N_GS  <- 500
  beta  <- parameter_set[[1]]
  P     <- parameter_set[[2]]
  gamma <- parameter_set[[3]]

  totg <- ranking$gene

  n_DE_GS      <- floor(N_GS * beta)
  n_DE_genes   <- floor(P * gamma)
  n_cnrt_genes <- P - n_DE_genes
  n_up_gs      <- round(n_DE_GS / 2)
  n_down_gs    <- n_DE_GS - n_up_gs

  set.seed(51294)

  # Sample up-regulated DE genes

  DE_UP <- sample(totg, n_up_gs * n_DE_genes)
  CNTR <- setdiff(totg, DE_UP)

  # Sample down-regulated DE genes
  DE_DOWN <- sample(CNTR, n_down_gs * n_DE_genes)
  CNTR <- setdiff(CNTR, DE_DOWN)
  DE <- c(DE_UP, DE_DOWN)

  save(DE_UP, DE_DOWN, CNTR, file = paste0(outdir, "/genes.Rdata"))

  pl <- vector("list", N_GS)

  cat("# DE GeneSets =\t", n_DE_GS,
      "\n# DE UP GeneSets =\t", n_up_gs,
      "\n# DE DOWN GeneSets =\t", n_down_gs,
      "\n# DE genes =\t", n_DE_genes,
      "\n# CNTR genes =\t", n_cnrt_genes, "\n")

  # Assign up-regulated DE genes to gene sets (without replacement across sets)
  for (i in 1:n_up_gs) {
    pl[[i]] <- c(
      sample(DE_UP, n_DE_genes, replace = FALSE),
      sample(CNTR, n_cnrt_genes, replace = FALSE)
    )
    DE_UP <- setdiff(DE_UP, pl[[i]][1:n_DE_genes])
  }

  # Assign down-regulated DE genes to gene sets
  for (i in (n_up_gs + 1):n_DE_GS) {
    pl[[i]] <- c(
      sample(DE_DOWN, n_DE_genes, replace = FALSE),
      sample(CNTR, n_cnrt_genes, replace = FALSE)
    )
    DE_DOWN <- setdiff(DE_DOWN, pl[[i]][1:n_DE_genes])
  }

  # Remaining gene sets: control only
  for (i in (n_DE_GS + 1):N_GS) {
    pl[[i]] <- sample(CNTR, P, replace = FALSE)
  }

  names(pl) <- c(
    paste0("DEGS_U", 1:n_up_gs),
    paste0("DEGS_D", (n_up_gs + 1):n_DE_GS),
    paste0("GS", (n_DE_GS + 1):N_GS)
  )

  check_DEG(pl, n_DE_GS, n_DE_genes, P)
  saveRDS(pl, file = paste0(outdir, "/pl.rds"))
}

# =============================================================================
# Standard Simulation Pipeline
# =============================================================================

#' Generate simulated data with controlled fold-change alterations
#'
#' Reads a normalized expression matrix, subsets to the specified number of
#' cells, generates DE gene sets, and applies fold-change multipliers to
#' create altered expression data for benchmarking.
#'
#' @param NORM_DATA_FILENAME Path to normalized expression matrix RDS file.
#' @param OUTDIR Output directory for simulation results.
#' @param NCELLS Vector of cell counts to simulate.
#' @param b Vector of beta values (fraction of DE gene sets).
#' @param p Vector of gene set sizes.
#' @param g Vector of gamma values (fraction of DE genes per set).
#' @param fc Vector of fold-change values.
generateSimulationData_UD <- function(NORM_DATA_FILENAME, OUTDIR,
                                      NCELLS, b, p, g, fc) {
  for (n in NCELLS) {
    data <- readRDS(file = NORM_DATA_FILENAME)
    data <- data[, 1:(n + 1)]

    gene_popularity <- rowSums(data[, 2:ncol(data)] > 0)
    gene_expression <- rowMeans(data[, 2:ncol(data)])

    gene_ranking <- data.frame(
      gene = data$`map$gene_id_ensg`,
      popularity = gene_popularity,
      expression = gene_expression
    )
    gene_ranking <- gene_ranking[with(gene_ranking, order(-popularity, expression)), ]
    gene_ranking_nonZero <- subset(gene_ranking, popularity >= 10)

    message("[*] Load or create gene sets")
    simulation_parameters <- expand.grid(b, p, g, fc)

    for (i in 1:nrow(simulation_parameters)) {
      alt_data <- data
      parameter_set <- simulation_parameters[i, ]
      attributes(parameter_set) <- NULL

      beta  <- parameter_set[[1]]
      P     <- parameter_set[[2]]
      gamma <- parameter_set[[3]]
      FC    <- parameter_set[[4]]

      OUTDIR_simulation <- paste0(
        OUTDIR, "/beta", beta, "_gamma", gamma, "_p", P, "_fc", FC, "_n", n
      )
      if (!dir.exists(OUTDIR_simulation)) dir.create(OUTDIR_simulation, recursive = TRUE)

      if (!file.exists(paste0(OUTDIR_simulation, "/genes.Rdata"))) {
        generate_DEG_popularity_UD(parameter_set, OUTDIR_simulation,
                                   ranking = gene_ranking_nonZero)

        load(paste0(OUTDIR_simulation, "/genes.Rdata"))
        no_fc_end <- round(n / 2) + 1
        fc_start <- round(n / 2) + 2

        # Apply fold-change to up-regulated genes in treatment cells
        alt_data[alt_data$`map$gene_id_ensg` %in% DE_UP, fc_start:n + 1] <-
          alt_data[alt_data$`map$gene_id_ensg` %in% DE_UP, fc_start:n + 1] * FC
        # Apply fold-change to down-regulated genes in control cells
        alt_data[alt_data$`map$gene_id_ensg` %in% DE_DOWN, 2:no_fc_end] <-
          alt_data[alt_data$`map$gene_id_ensg` %in% DE_DOWN, 2:no_fc_end] * FC

        colnames(alt_data) <- c(
          "ensembl_gene_id",
          paste0("normal_", 1:round(n / 2)),
          paste0("FC_", (round(n / 2) + 1):n)
        )
        saveRDS(alt_data, paste0(OUTDIR_simulation, "/TPM_proteincoding.rds"))

        metadata <- data.frame(
          Sample = colnames(alt_data)[2:ncol(alt_data)],
          metadata_features = c(rep("normal", round(n / 2)), rep("FC", round(n / 2)))
        )
        write.table(metadata, file = paste0(OUTDIR_simulation, "/metadata.txt"),
                    quote = FALSE, row.names = FALSE, sep = "\t")
        rm(alt_data)
      }
    }
  }
}

# =============================================================================
# Dropout-Augmented Simulation Pipeline
# =============================================================================

#' Generate simulated data with additional dropout events
#'
#' Similar to generateSimulationData_UD but introduces random dropout events
#' (zero-inflation) before normalization, allowing benchmarking under varying
#' levels of data sparsity.
#'
#' @param RAW_DATA Raw count matrix.
#' @param PROB Vector of dropout probabilities (probability of retaining a count).
#' @param SEED Vector of random seeds for reproducible dropout realizations.
#' @param OUTDIR Output directory.
#' @param NCELLS Vector of cell counts.
#' @param b Vector of beta values.
#' @param p Vector of gene set sizes.
#' @param g Vector of gamma values.
#' @param fc Vector of fold-change values.
generateSimulationData_UD_drop <- function(RAW_DATA, PROB, SEED,
                                           OUTDIR, NCELLS, b, p, g, fc) {
  for (n in NCELLS) {
    message("[*] Read counts")
    counts <- RAW_DATA[, 1:n]

    for (prob in PROB) {
      message("[*] PROB: ", prob)

      for (seed in SEED) {
        message("[*] SEED: ", seed)
        set.seed(seed = seed)

        message("[*] Add zeroes (dropout)")
        drop <- apply(counts, c(1, 2), function(ev) {
          if (ev != 0) rbinom(1, 1, prob = prob) * ev else ev
        })

        data <- fromCountsToTPMs(
          drop, "annotation/reference_hg19_GRCh37_proteincoding_lengths.rds",
          gene_encoding = "ENSEMBL"
        )
        gene_popularity <- rowSums(data[, 2:ncol(data)] > 0)
        gene_expression <- rowMeans(data[, 2:ncol(data)])

        gene_ranking <- data.frame(
          gene = data$`map$gene_id_ensg`,
          popularity = gene_popularity,
          expression = gene_expression
        )
        gene_ranking <- gene_ranking[with(gene_ranking, order(-popularity, expression)), ]
        gene_ranking_nonZero <- subset(gene_ranking, popularity >= 10)

        message("[*] Create gene sets")
        simulation_parameters <- expand.grid(b, p, g, fc)

        for (i in 1:nrow(simulation_parameters)) {
          alt_data <- data
          parameter_set <- simulation_parameters[i, ]
          attributes(parameter_set) <- NULL

          beta  <- parameter_set[[1]]
          P     <- parameter_set[[2]]
          gamma <- parameter_set[[3]]
          FC    <- parameter_set[[4]]

          OUTDIR_simulation <- paste0(
            OUTDIR, "/beta", beta, "_gamma", gamma, "_p", P, "_fc", FC,
            "_n", n, "_P", P, "_PROB", prob, "_seed", seed
          )
          if (!dir.exists(OUTDIR_simulation)) dir.create(OUTDIR_simulation, recursive = TRUE)

          if (!file.exists(paste0(OUTDIR_simulation, "/genes.Rdata"))) {
            generate_DEG_popularity_UD(parameter_set, OUTDIR_simulation,
                                       ranking = gene_ranking_nonZero)

            load(paste0(OUTDIR_simulation, "/genes.Rdata"))
            no_fc_end <- round(n / 2) + 1
            fc_start <- round(n / 2) + 2

            alt_data[alt_data$`map$gene_id_ensg` %in% DE_UP, fc_start:n + 1] <-
              alt_data[alt_data$`map$gene_id_ensg` %in% DE_UP, fc_start:n + 1] * FC
            alt_data[alt_data$`map$gene_id_ensg` %in% DE_DOWN, 2:no_fc_end] <-
              alt_data[alt_data$`map$gene_id_ensg` %in% DE_DOWN, 2:no_fc_end] * FC

            colnames(alt_data) <- c(
              "ensembl_gene_id",
              paste0("normal_", 1:round(n / 2)),
              paste0("FC_", (round(n / 2) + 1):n)
            )
            saveRDS(alt_data, paste0(OUTDIR_simulation, "/TPM_proteincoding.rds"))

            metadata <- data.frame(
              Sample = colnames(alt_data)[2:ncol(alt_data)],
              metadata_features = c(rep("normal", round(n / 2)), rep("FC", round(n / 2)))
            )
            write.table(metadata, file = paste0(OUTDIR_simulation, "/metadata.txt"),
                        quote = FALSE, row.names = FALSE, sep = "\t")
            rm(alt_data)
          }
        }
      }
    }
  }
}

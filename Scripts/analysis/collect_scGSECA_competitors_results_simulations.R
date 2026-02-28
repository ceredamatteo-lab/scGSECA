# =============================================================================
# Collect scGSECA and Competitor Simulation Results
# =============================================================================
#
# Description:
#   Collects enrichment results from simulation runs for scGSECA and three
#   competitor methods (ssGSEA, GSVA, UCell).  For each method the script
#   reads per-simulation result files, computes classification metrics
#   (TP, FP, FN, Precision, Recall, F1), and generates faceted comparison
#   plots (F1, Precision, Recall, Type I error, Type II error).
#
# Usage:
#   source("Scripts/analysis/collect_scGSECA_competitors_results_simulations.R")
#
#   # 1. Collect results for each method:
#   scgseca_res <- collect_scgseca_results(results_dir, split_index)
#   method_res  <- collect_competitor_results(results_dir, "ssGSEA", split_index)
#
#   # 2. Compute metrics:
#   scgseca_metrics <- compute_simulation_metrics(scgseca_res)
#
#   # 3. Plot individual method or combined comparison:
#   plot_metric(scgseca_metrics, metric = "F1", output_pdf = "F1_scGSECA.pdf")
#   plot_all_methods_comparison(list_of_metrics, output_dir)
#
# Dependencies:
#   ggplot2, reshape2
# =============================================================================

# --- Load packages -----------------------------------------------------------

options(stringsAsFactors = FALSE)
library(ggplot2)
library(reshape2)

# --- Constants ---------------------------------------------------------------

# Regex to split parameter prefixes (e.g., "b0.1") into letter and number parts
PARAM_SPLIT_REGEX <- "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])"

# Total number of gene sets in the simulation
TOTAL_GENE_SETS <- 100

# Colour palette for single-method faceted plots (beta-gamma combinations)
PALETTE_SINGLE <- c("#98c1d9", "#3d5a80", "#ffb703", "#d62828")

# Colour palette for multi-method comparison plots
PALETTE_MULTI <- c("#1b998b", "#2e294e", "#f46036", "#c5d86d")

# --- Collect scGSECA simulation results --------------------------------------

#' Collect scGSECA simulation results from a directory
#'
#' Reads all \code{contrast_res} RDS files produced by scGSECA simulation
#' runs and extracts the number of significant gene sets and the number
#' of true DEG gene sets.
#'
#' @param results_dir Character. Directory containing simulation
#'   subdirectories with \code{contrast_res} files.
#' @param split_index Integer. Position of the simulation name in the
#'   file path after splitting on \code{"/"}.
#' @return A data frame with columns: simulation, N_sig, nFC_nsig, TOT_GS.
collect_scgseca_results <- function(results_dir, split_index) {

  files <- list.files(
    path = results_dir, pattern = "contrast_res",
    full.names = TRUE, recursive = TRUE
  )

  results <- data.frame(
    simulation = character(),
    N_sig      = numeric(),
    nFC_nsig   = numeric(),
    stringsAsFactors = FALSE
  )

  for (filepath in files) {
    df <- readRDS(filepath)
    sim_name <- unlist(strsplit(filepath, "/"))[split_index]
    res <- df$FC$res

    row <- list(
      simulation = sim_name,
      N_sig      = nrow(res),
      nFC_nsig   = length(grep("DEG", res$gene_set))
    )
    results <- rbind.data.frame(results, row)
  }

  results$TOT_GS <- TOTAL_GENE_SETS
  results
}

# --- Collect competitor simulation results -----------------------------------

#' Collect competitor method simulation results from a directory
#'
#' Reads enrichment RDS files for a competitor method (ssGSEA, GSVA, or
#' UCell) and extracts summary counts per simulation.
#'
#' @param results_dir Character. Directory containing enrichment RDS files.
#' @param method_name Character. Name of the method (used for labelling).
#' @param split_index Integer. Position of the simulation name in the
#'   file path after splitting on \code{"/"}.
#' @return A data frame with columns: simulation, N_sig, nFC_nsig, TOT_GS.
collect_competitor_results <- function(results_dir, method_name, split_index) {

  files <- list.files(
    path = results_dir, pattern = "enrichment",
    full.names = TRUE, recursive = TRUE
  )

  results <- data.frame(
    simulation = character(),
    N_sig      = numeric(),
    nFC_nsig   = numeric(),
    stringsAsFactors = FALSE
  )

  for (filepath in files) {
    df <- readRDS(filepath)
    sim_name <- unlist(strsplit(filepath, "/"))[split_index]
    sim_name <- gsub("enrichments_", "", sim_name)
    sim_name <- gsub("\\.rds$", "", sim_name)

    row <- list(
      simulation = sim_name,
      N_sig      = nrow(df),
      nFC_nsig   = length(grep("DEG", rownames(df)))
    )
    results <- rbind.data.frame(results, row)
  }

  results$TOT_GS <- TOTAL_GENE_SETS
  results
}

# --- Parse simulation parameters ---------------------------------------------

#' Parse simulation parameter names from the simulation identifier
#'
#' Splits the simulation name (e.g., "b0.1_g0.5_p10_fc2_n600") into
#' individual numeric parameters: beta, gamma, p, fc, n_cells.
#'
#' @param sim_df Data frame with a \code{simulation} column.
#' @return The input data frame with added columns: beta, gamma, p, fc,
#'   n_cells.
parse_simulation_params <- function(sim_df) {

  params <- do.call(rbind, strsplit(sim_df$simulation, "_", perl = TRUE))
  param_names <- c("beta", "gamma", "p", "fc", "n_cells")
  colnames(params) <- param_names

  sim_df <- cbind(sim_df, params, stringsAsFactors = FALSE)

  for (col in param_names) {
    sim_df[[col]] <- as.numeric(
      sapply(
        strsplit(sim_df[[col]], PARAM_SPLIT_REGEX, perl = TRUE),
        "[[", 2
      )
    )
  }

  sim_df
}

# --- Compute classification metrics -----------------------------------------

#' Compute classification metrics for simulation results
#'
#' Calculates true positives, false positives, false negatives, Precision,
#' Recall, and F1 score from collected simulation results.
#'
#' @param sim_df Data frame returned by \code{collect_scgseca_results()} or
#'   \code{collect_competitor_results()}.
#' @return The input data frame augmented with columns: beta, gamma, p, fc,
#'   n_cells, TP, FP, FN, Precision, Recall, F1, beta_gamma.
compute_simulation_metrics <- function(sim_df) {

  sim_df <- parse_simulation_params(sim_df)

  # True positives = fraction of perturbed gene sets * total gene sets
  sim_df$TP <- TOTAL_GENE_SETS * sim_df$beta

  # False positives = significant but not truly DEG
  sim_df$FP <- sim_df$N_sig - sim_df$nFC_nsig

  # False negatives = truly DEG but not detected
  sim_df$FN <- sim_df$TP - sim_df$nFC_nsig

  # Classification metrics
  sim_df$Precision <- sim_df$TP / (sim_df$TP + sim_df$FP)
  sim_df$Recall    <- sim_df$TP / (sim_df$TP + sim_df$FN)
  sim_df$F1        <- sim_df$TP / (sim_df$TP + (sim_df$FN + sim_df$FP) / 2)

  # Composite label for plotting
  sim_df$beta_gamma <- paste0(sim_df$beta, "-", sim_df$gamma)

  sim_df
}

# --- Single-method plotting --------------------------------------------------

#' Plot a single metric for one method
#'
#' Creates a faceted line+point plot of a performance metric (F1, Precision,
#' or Recall) across fold-change values, faceted by simulation parameters.
#'
#' @param sim_df Data frame with computed metrics (output of
#'   \code{compute_simulation_metrics()}).
#' @param metric Character. Column name to plot on the y-axis
#'   (\code{"F1"}, \code{"Precision"}, or \code{"Recall"}).
#' @param output_pdf Character or NULL. If non-NULL, the plot is saved to
#'   this PDF path.
#' @param width Numeric. PDF width in inches (default 7).
#' @param height Numeric. PDF height in inches (default 2).
#' @return A ggplot object (invisibly if saved to PDF).
plot_metric <- function(sim_df, metric = "F1",
                        output_pdf = NULL,
                        width = 7, height = 2) {

  p <- ggplot(sim_df) +
    geom_line(aes(
      x = factor(fc), y = .data[[metric]],
      group = factor(beta_gamma), color = factor(beta_gamma)
    )) +
    geom_point(aes(
      x = factor(fc), y = .data[[metric]],
      group = factor(beta_gamma), color = factor(beta_gamma)
    )) +
    ylim(0, 1) +
    facet_grid(~ p + beta) +
    theme_bw() +
    scale_color_manual(values = PALETTE_SINGLE) +
    labs(color = "beta-gamma", x = "FC", y = metric) +
    theme(strip.background = element_rect(fill = "#d7e3fc"))

  if (!is.null(output_pdf)) {
    pdf(output_pdf, width = width, height = height)
    print(p)
    dev.off()
  }

  invisible(p)
}

# --- Multi-method comparison plotting ----------------------------------------

#' Plot a comparison metric across all methods
#'
#' Creates a faceted line+point plot comparing a metric across methods
#' (scGSECA, ssGSEA, GSVA, UCell).
#'
#' @param combined_df Data frame with a \code{method} column and computed
#'   metrics for all methods (row-bound output of
#'   \code{compute_simulation_metrics()}).
#' @param metric Character. Column name to plot on the y-axis.
#' @param y_label Character. Label for the y-axis.
#' @param output_pdf Character or NULL. If non-NULL, the plot is saved to
#'   this PDF path.
#' @param width Numeric. PDF width in inches (default 9).
#' @param height Numeric. PDF height in inches (default 2).
#' @param facet_formula Formula for \code{facet_grid()} (default
#'   \code{beta ~ p + gamma}).
#' @return A ggplot object (invisibly if saved to PDF).
plot_comparison <- function(combined_df, metric, y_label = metric,
                            output_pdf = NULL,
                            width = 9, height = 2,
                            facet_formula = beta ~ p + gamma) {

  p <- ggplot(combined_df) +
    geom_line(aes(
      x = factor(fc), y = .data[[metric]],
      group = method, color = method
    )) +
    geom_point(aes(
      x = factor(fc), y = .data[[metric]],
      group = method, color = method
    )) +
    facet_grid(facet_formula) +
    theme_bw() +
    scale_color_manual(values = PALETTE_MULTI) +
    labs(color = "Method", x = "FC", y = y_label) +
    theme(strip.background = element_rect(fill = "#d7e3fc"))

  if (!is.null(output_pdf)) {
    pdf(output_pdf, width = width, height = height)
    print(p)
    dev.off()
  }

  invisible(p)
}

# --- Orchestration: collect, compute, and combine all methods ----------------

#' Collect and compute metrics for all methods
#'
#' Convenience wrapper that collects simulation results for scGSECA and
#' three competitor methods, computes classification metrics, attaches a
#' method label, and row-binds everything into a single data frame.
#'
#' @param scgseca_dir Character. Directory with scGSECA contrast_res files.
#' @param ssgsea_dir  Character. Directory with ssGSEA enrichment files.
#' @param gsva_dir    Character. Directory with GSVA enrichment files.
#' @param ucell_dir   Character. Directory with UCell enrichment files.
#' @param scgseca_split_index Integer. Path split index for scGSECA files.
#' @param competitor_split_index Integer. Path split index for competitor
#'   files.
#' @return A data frame with all methods combined, including a
#'   \code{method} column.
collect_all_methods <- function(scgseca_dir, ssgsea_dir, gsva_dir, ucell_dir,
                                scgseca_split_index,
                                competitor_split_index) {

  scgseca <- collect_scgseca_results(scgseca_dir, scgseca_split_index)
  scgseca <- compute_simulation_metrics(scgseca)
  scgseca$method <- "scGSECA"

  ssgsea <- collect_competitor_results(ssgsea_dir, "ssGSEA", competitor_split_index)
  ssgsea <- compute_simulation_metrics(ssgsea)
  ssgsea$method <- "ssGSEA"

  gsva <- collect_competitor_results(gsva_dir, "GSVA", competitor_split_index)
  gsva <- compute_simulation_metrics(gsva)
  gsva$method <- "GSVA"

  ucell <- collect_competitor_results(ucell_dir, "UCell", competitor_split_index)
  ucell <- compute_simulation_metrics(ucell)
  ucell$method <- "UCell"

  combined <- rbind.data.frame(scgseca, ssgsea, gsva, ucell)
  combined
}

# --- Generate all comparison plots -------------------------------------------

#' Generate the full set of comparison plots
#'
#' Produces PDF plots for Type I error, Type II error, and F1 across all
#' methods, plus per-method F1, Precision, and Recall plots.
#'
#' @param combined_df Data frame returned by \code{collect_all_methods()}.
#' @param output_dir Character. Directory where PDFs will be saved.
#' @param suffix Character. Suffix appended to file names (e.g., "n600").
#' @return Invisibly returns NULL.
generate_all_plots <- function(combined_df, output_dir, suffix = "n600") {

  # Type I error
  combined_df$type_I_error <- combined_df$FP / TOTAL_GENE_SETS
  plot_comparison(
    combined_df,
    metric     = "type_I_error",
    y_label    = "Type I error",
    output_pdf = file.path(output_dir, paste0("TypeIerror_allMethods_", suffix, ".pdf"))
  )

  # Type II error
  combined_df$type_II_error <- combined_df$FN / TOTAL_GENE_SETS
  plot_comparison(
    combined_df,
    metric        = "type_II_error",
    y_label       = "Type II error",
    output_pdf    = file.path(output_dir, paste0("TypeIIerror_allMethods_", suffix, ".pdf")),
    facet_formula = ~ p + beta + gamma
  )

  # F1 comparison
  plot_comparison(
    combined_df,
    metric        = "F1",
    output_pdf    = file.path(output_dir, paste0("F1_allMethods_", suffix, ".pdf")),
    facet_formula = ~ p + beta + gamma
  )

  invisible(NULL)
}

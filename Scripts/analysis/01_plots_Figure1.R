# =============================================================================
# Title:       Figure 1 -- Expression profiles and model proportions
# Description: Generates panels for Figure 1 of the scGSECA paper:
#              (A) Per-cell expression density profiles across datasets,
#              (B) Proportion of unimodal vs bimodal genes per dataset,
#              (C) Skewness of unimodal gene distributions,
#              (D) Number of expressed genes stratified by modality class.
# Usage:       Source this file, then call the individual panel functions
#              with appropriate input paths and output directories.
# =============================================================================

# --- Library Dependencies ----------------------------------------------------

library(plyr)
library(dplyr)
library(stringr)
library(ggplot2)
library(e1071)
library(reshape2)
library(ggsignif)

# --- Constants ---------------------------------------------------------------

DATASET_ORDER <- c("tonsil", "gbm", "development", "prostate")
DATASET_COLORS <- c("#44AA99", "#88CCEE", "#DDCC77", "#CC6677")

# --- Panel A: Expression Profiles --------------------------------------------

#' Plot per-cell expression density profiles across datasets
#'
#' Reads TPM-normalized datasets, samples a subset of cells from each,
#' and plots log2(TPM) density curves faceted by dataset.
#'
#' @param data_dir  Character; path to directory containing *_TPM_proteincoding
#'   RDS files.
#' @param output_dir  Character; path to directory for saving output files.
#' @param sampling  Integer; number of cells to sample per dataset for
#'   visualization (default: 30).
#' @param seed  Integer; random seed for reproducible cell sampling
#'   (default: 51294).
#' @return A list with elements: plot (ggplot object), expressed_genes
#'   (summary data.frame), profile_data (melted expression data.frame).
plot_expression_profiles <- function(data_dir,
                                     output_dir,
                                     sampling = 30,
                                     seed = 51294) {

  f <- list.files(
    path = data_dir,
    recursive = FALSE,
    pattern = "proteincoding",
    full.names = TRUE
  )

  expressed_genes <- data.frame()
  M <- data.frame()

  for (i in f) {
    data <- readRDS(i)
    df_name <- str_match(i, "t_scGSECA/\\s*(.*?)\\s*_TPM_pro")[, 2]
    data <- data[, !names(data) == "ensembl_gene_id"]
    data[data < 1] <- 0

    eg <- apply(data, 2, function(x) sum(x > 0))
    expressed_genes <- rbind.data.frame(
      expressed_genes,
      c(df_name, mean(eg), sd(eg))
    )

    set.seed(seed)
    m <- data[, sample(1:ncol(data), size = sampling, replace = FALSE)]
    m <- melt(m)
    m$value <- log2(m$value)
    m <- subset(m, is.finite(value))
    m$df <- df_name

    M <- rbind(M, m)
    rm(m)
  }

  colnames(expressed_genes) <- c("df", "mean", "sd")
  expressed_genes[, 2:3] <- apply(
    expressed_genes[, 2:3], 2,
    function(c) as.numeric(as.character(c))
  )

  # Density plot
  p_density <- ggplot(M, aes(x = value)) +
    geom_density(aes(
      group = variable,
      color = factor(df, levels = DATASET_ORDER)
    ), alpha = 0.5) +
    scale_color_manual(values = DATASET_COLORS) +
    geom_density(aes(x = value)) +
    theme_minimal() +
    xlab("log(TPM)") +
    ylab("Density") +
    facet_wrap(~ factor(df, levels = DATASET_ORDER), 4) +
    xlim(-7, 16) +
    theme(legend.position = "none")

  # Bar plot of expressed genes
  p_expressed <- ggplot(expressed_genes, aes(x = reorder(df, mean), y = mean)) +
    geom_bar(
      stat = "identity", color = "black",
      position = position_dodge(), fill = "lightblue3"
    ) +
    geom_errorbar(
      aes(ymin = mean - sd, ymax = mean + sd),
      width = 0.2, position = position_dodge(0.9)
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 14, angle = 90)) +
    xlab("")

  # Save outputs
  if (!is.null(output_dir)) {
    dir.create(file.path(output_dir, "Figures"),
               showWarnings = FALSE, recursive = TRUE)

    saveRDS(M, file.path(output_dir, "expr_profiles_samplingFrom_all_df_log2TPM.rds"))

    pdf(file.path(output_dir, "Figures", "Expression_profiles_smart-seq2_datasets.pdf"))
    print(p_density)
    dev.off()

    pdf(file.path(output_dir, "Figures", "Expressed_genes_smart-seq2_datasets.pdf"))
    print(p_expressed)
    dev.off()
  }

  return(list(
    plot_density = p_density,
    plot_expressed = p_expressed,
    expressed_genes = expressed_genes,
    profile_data = M
  ))
}

# --- Panel B: Model Proportions ----------------------------------------------

#' Plot proportion of unimodal vs bimodal genes per dataset
#'
#' Reads ParameterSuggestions files from the preprocessing step and summarizes
#' the proportion of genes assigned to unimodal or bimodal distributions.
#'
#' @param preproc_dir  Character; path to directory containing
#'   ParameterSuggestions RDS files.
#' @param output_dir   Character; path for saving output files.
#' @return A list with elements: plot (ggplot object), proportions (data.frame),
#'   assignments (data.frame of per-gene model assignments).
plot_model_proportions <- function(preproc_dir, output_dir) {

  g <- list.files(
    path = preproc_dir,
    recursive = FALSE,
    pattern = "ParameterSuggestions",
    full.names = TRUE
  )

  df <- data.frame()
  assignments <- data.frame()

  for (i in g) {
    data <- readRDS(i)
    df_name <- str_match(i, "Suggestions_boot10_\\s*(.*?)\\s*_TPM_")[, 2]
    df <- rbind.data.frame(df, c(df_name, prop.table(table(data$mfs_model))))

    tmp <- data[, c("sampleID", "mfs_model")]
    tmp$dataset <- df_name
    assignments <- rbind.data.frame(assignments, tmp)
    rm(tmp)
  }

  colnames(df) <- c("data", "unimodals", "bimodals")
  df <- melt(df, measure.vars = c("unimodals", "bimodals"))
  df$value <- as.numeric(as.character(df$value))

  p <- ggplot(df, aes(
    x = factor(data, levels = DATASET_ORDER),
    y = value
  )) +
    scale_fill_manual(values = c("olivedrab3", "darkgreen")) +
    geom_bar(
      stat = "identity", aes(fill = variable),
      position = "dodge", width = 0.60
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 14, angle = 90)) +
    xlab("")

  if (!is.null(output_dir)) {
    saveRDS(assignments, file.path(output_dir, "assigned_model_all_datasets.rds"))
    saveRDS(df, file.path(output_dir, "Proportion_unimod_bimod.rds"))

    pdf(file.path(output_dir, "Figures", "Proportion_unimod_bimod.pdf"))
    print(p)
    dev.off()
  }

  return(list(plot = p, proportions = df, assignments = assignments))
}

# --- Panel C: Skewness of Unimodal Genes -------------------------------------

#' Plot skewness of unimodal gene expression distributions
#'
#' Computes Fano factor and skewness for each gene, stratified by model
#' assignment, and produces a boxplot of skewness across datasets.
#'
#' @param profile_rds  Character; path to the full expression profile RDS file
#'   (expr_profiles_all_df_log2TPM.rds).
#' @param assignments_rds  Character; path to model assignments RDS file.
#' @param output_dir  Character; path for saving output files.
#' @return A list with elements: plot (ggplot object), test_unimodals
#'   (data.frame with Fano factor, skewness, model, dataset).
plot_unimodal_skewness <- function(profile_rds, assignments_rds, output_dir) {

  total_M <- readRDS(profile_rds)
  assignments <- readRDS(assignments_rds)

  test_unimodals <- total_M %>%
    dplyr::group_by(variable) %>%
    dplyr::summarize(
      FanoFactor = (sd(value)^2) / mean(value),
      skewness = skewness(value)
    )

  assignments <- assignments[order(match(assignments$sampleID,
                                         test_unimodals$variable)), ]

  test_unimodals <- cbind.data.frame(
    test_unimodals,
    assignments[, c("mfs_model", "dataset")]
  )

  test_unimodals$dataset <- factor(test_unimodals$dataset,
                                   levels = DATASET_ORDER)

  p <- ggplot(subset(test_unimodals, mfs_model == 1)) +
    geom_boxplot(
      aes(x = dataset, y = skewness),
      fill = "steelblue3", color = "steelblue", alpha = 0.4
    ) +
    theme_minimal() +
    geom_hline(yintercept = 0, color = "red")

  if (!is.null(output_dir)) {
    pdf(file.path(output_dir, "Figures", "skewness_unimodals.pdf"),
        width = 4, height = 3)
    print(p)
    dev.off()
  }

  # One-sample t-tests against mu = 0
  for (ds in DATASET_ORDER) {
    vals <- as.numeric(subset(test_unimodals,
                              mfs_model == 1 & dataset == ds)$skewness)
    cat("\n--- Skewness t-test for", ds, "---\n")
    print(t.test(vals, mu = 0))
  }

  return(list(plot = p, test_unimodals = test_unimodals))
}

# --- Panel D: Expressed Genes by Model Class ---------------------------------

#' Plot number of expressed genes stratified by unimodal/bimodal class
#'
#' Reads normalized datasets, counts expressed genes per cell, merges with
#' model assignments, and produces boxplots with significance annotations.
#'
#' @param data_dir  Character; path to directory containing TPM RDS files.
#' @param assignments  Data.frame with columns sampleID, mfs_model, dataset.
#' @param output_dir  Character; path for saving output files.
#' @return A list with elements: plot (ggplot object), data (merged data.frame).
plot_expressed_genes_by_model <- function(data_dir, assignments, output_dir) {

  f <- list.files(
    path = data_dir,
    recursive = FALSE,
    pattern = "proteincoding",
    full.names = TRUE
  )

  df_expr <- data.frame()

  for (i in f) {
    data <- readRDS(i)
    df_name <- str_match(i, "t_scGSECA/\\s*(.*?)\\s*_TPM_pro")[, 2]
    data <- data[, !names(data) == "ensembl_gene_id"]
    data <- data[which(rowSums(data > 0) > 10), ]

    eg <- apply(data, 2, function(x) sum(x > 0))

    DF <- cbind.data.frame(eg, colnames(data))
    DF$df <- df_name

    df_expr <- rbind.data.frame(df_expr, DF)
  }

  colnames(df_expr) <- c("expressed_genes", "cell", "dataset")

  merged_data <- merge(df_expr, assignments, by.x = "cell", by.y = "sampleID")

  p <- ggplot(merged_data, aes(
    x = factor(mfs_model),
    y = expressed_genes,
    fill = factor(mfs_model)
  )) +
    geom_boxplot() +
    scale_fill_manual(values = c("olivedrab3", "darkgreen")) +
    ggsignif::geom_signif(
      comparisons = list(c(1, 2)),
      map_signif_level = c("***" = 0.001, "**" = 0.01, "*" = 0.05)
    ) +
    theme_bw() +
    facet_grid(~ factor(dataset.y, levels = DATASET_ORDER))

  if (!is.null(output_dir)) {
    pdf(file.path(output_dir, "Figures", "expressed_genes_strat.pdf"),
        width = 6, height = 4)
    print(p)
    dev.off()
  }

  return(list(plot = p, data = merged_data))
}

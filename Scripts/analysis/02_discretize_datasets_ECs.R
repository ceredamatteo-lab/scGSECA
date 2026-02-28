# ==============================================================================
# Title:       Discretize Datasets into Expression Classes (ECs)
# Description: Discretizes single-cell gene expression datasets into expression
#              classes using Gaussian mixture model fits (unimodal and bimodal).
#              Provides functions to:
#              - Prepare dataset inputs (unimodal/bimodal split)
#              - Run discretization across a range of EC numbers (2-10)
#              - Build discretized expression matrices from per-sample results
#              - Re-discretize bimodal cells without re-fitting (NF variant)
#              - Summarize EC class populations and compute inter-class distances
#              - Visualize EC distributions and UMAP embeddings with ARI scores
#
# Usage:       Source this file, then call the workflow functions with
#              appropriate paths and parameters for each dataset.
#
# Arguments:   See individual function documentation below.
#
# Dependencies: plyr, dplyr, ggplot2, matrixStats, gridExtra, stringr,
#               uwot, mclust, reshape2
#               External sources:
#                 02_config_discretize_gaussians.R
#                 02_config_discretize_bimodals.R
# ==============================================================================

library(plyr)
library(dplyr)
library(ggplot2)
library(matrixStats)
library(gridExtra)
library(stringr)
library(uwot)
library(mclust)


# --- Helper Functions ---------------------------------------------------------

#' Build a discretized expression matrix from per-sample expression class lists
#'
#' @param expr_obj List returned by get_mixture_expr_class_gaussian or
#'   get_mixture_expr_class_bimodals_PROVA, containing an `expr_class` element.
#' @return A data.frame with gene IDs in the first column and numeric expression
#'   classes for each sample in subsequent columns.
build_discretized_matrix <- function(expr_obj) {
  names_samples <- names(expr_obj$expr_class)
  list_samples <- lapply(expr_obj$expr_class, function(x) {
    x[, c("geneID", "expr_class")]
  })
  list_samples <- Map(cbind, list_samples, new_clumn = names(list_samples))
  list_samples <- lapply(list_samples, function(x) {
    colnames(x)[2] <- x[1, "new_clumn"]
    return(x[, 1:2])
  })

  discretized_matrix <- Reduce(
    function(x, y) merge(x = x, y = y, by = "geneID"),
    list_samples
  )
  rownames(discretized_matrix) <- discretized_matrix[, 1]
  discretized_matrix <- cbind.data.frame(
    discretized_matrix$geneID,
    sapply(discretized_matrix[, 2:ncol(discretized_matrix)], as.numeric)
  )
  return(discretized_matrix)
}


#' Prepare unimodal and bimodal subsets from expression matrix and suggestions
#'
#' @param M Expression matrix with gene IDs in the first column.
#' @param suggestions Data.frame of parameter suggestions from preprocessing,
#'   with a `mfs_model` column (1 = unimodal, 2 = bimodal).
#' @param L Character vector of sample labels (CASE/CNTR).
#' @return A named list with elements: M_uni, L_uni, M_bi, L_bi, sugg_bi.
prepare_modality_subsets <- function(M, suggestions, L) {
  unimodals <- which(suggestions$mfs_model == 1)
  bimodals <- which(suggestions$mfs_model == 2)

  M_uni <- M[, c(1, (unimodals + 1))]
  L_uni <- L[unimodals]

  M_bi <- M[, c(1, (bimodals + 1))]
  L_bi <- L[bimodals]
  sugg_bi <- suggestions[bimodals, ]
  sugg_bi <- split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))

  return(list(
    M_uni = M_uni, L_uni = L_uni,
    M_bi = M_bi, L_bi = L_bi, sugg_bi = sugg_bi
  ))
}


#' Discretize unimodal cells across a range of expression classes
#'
#' @param expr_uni Expression object from get_expression_dataset for unimodal
#'   cells.
#' @param ec_range Integer vector of EC numbers to iterate over (default 2:8).
#' @param df_name Character string identifying the dataset (used in filenames).
#' @param output_dir Directory to save output RDS files.
#' @param posterior_cutoff Posterior probability cutoff (default NULL, not
#'   passed).
#' @return Invisibly returns NULL. Side effect: saves expression objects and
#'   discretized matrices as RDS files.
discretize_unimodal <- function(expr_uni, ec_range = 2:8, df_name,
                                output_dir = ".", posterior_cutoff = NULL) {
  for (i in ec_range) {
    if (is.null(posterior_cutoff)) {
      expr <- get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01,
                                              NCLASS = i)
    } else {
      expr <- get_mixture_expr_class_gaussian(expr_uni, ne_value = 0.01,
                                              NCLASS = i,
                                              posterior.cutoff = posterior_cutoff)
    }
    saveRDS(expr, file.path(output_dir,
                            paste0("expressionObj_uni", i, "EC_", df_name, ".rds")))

    discretized_matrix <- build_discretized_matrix(expr)
    saveRDS(discretized_matrix, file.path(output_dir,
                                          paste0("discretized_exprMatr_uni", i, "EC_", df_name, ".rds")))
  }
  invisible(NULL)
}


#' Discretize bimodal cells across a range of expression classes
#'
#' @param expr_bi Expression object from get_expression_dataset for bimodal
#'   cells.
#' @param sugg_bi List of per-sample suggestion data.frames for bimodal cells.
#' @param ec_range Integer vector of EC numbers to iterate over (default 2:8).
#' @param df_name Character string identifying the dataset (used in filenames).
#' @param output_dir Directory to save output RDS files.
#' @param posterior_cutoff Posterior probability cutoff (default NULL = use
#'   function default of 0.9).
#' @return Invisibly returns NULL. Side effect: saves expression objects and
#'   discretized matrices as RDS files.
discretize_bimodal <- function(expr_bi, sugg_bi, ec_range = 2:8, df_name,
                               output_dir = ".", posterior_cutoff = NULL) {
  for (i in ec_range) {
    if (is.null(posterior_cutoff)) {
      expr <- get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi,
                                                    ne_value = 0.01, NCLASS = i)
    } else {
      expr <- get_mixture_expr_class_bimodals_PROVA(expr_bi, sugg_bi,
                                                    ne_value = 0.01, NCLASS = i,
                                                    posterior.cutoff = posterior_cutoff)
    }
    saveRDS(expr, file.path(output_dir,
                            paste0("expressionObj_bim", i, "EC_", df_name, ".rds")))

    discretized_matrix <- build_discretized_matrix(expr)
    saveRDS(discretized_matrix, file.path(output_dir,
                                          paste0("discretized_exprMatr_bim", i, "EC_", df_name, ".rds")))
  }
  invisible(NULL)
}


#' Re-discretize bimodal cells without re-fitting the mixture model (NF variant)
#'
#' Takes an existing expression object (with a fitted mixture model) and
#' re-assigns expression classes for a range of EC numbers without re-fitting.
#'
#' @param expr_obj Expression object (list with `expr_class` and
#'   `mixture_model`).
#' @param NCLASS Number of expression classes to assign (default 2).
#' @param ncor Number of cores (default 2, unused in current implementation).
#' @param posterior.cutoff Posterior cutoff for class assignment (default 0.8).
#' @return A list with `expr_class` (re-assigned) and `mixture_model`
#'   (unchanged).
get_mixture_expr_class_bimodals_senzaFIT <- function(expr_obj,
                                                     NCLASS = 2,
                                                     ncor = 2,
                                                     posterior.cutoff = 0.8) {
  l <- expr_obj$expr_class
  nClass <- paste0("Class", NCLASS, "_bimodals")

  message("[*] DD Setting expression classes ...")
  l <- lapply(l, function(x) {
    x[, !colnames(x) %in% c("st1", "st2", "lambda1", "lambda2")]
  })
  function_to_apply <- get(paste0("set_expression_class_on_posterior",
                                  NCLASS, "classes"))
  l <- suppressMessages(lapply_pb(l, function_to_apply,
                                  posterior_cutoff = posterior.cutoff,
                                  nClass = nClass))

  return(list(
    expr_class = l,
    mixture_model = expr_obj$mixture_model
  ))
}


#' Discretize bimodal cells without re-fitting across a range of ECs
#'
#' @param expr_obj Expression object from a previous bimodal fit.
#' @param ec_range Integer vector of EC numbers (default 2:10).
#' @param df_name Character string identifying the dataset (used in filenames).
#' @param output_dir Directory to save output RDS files.
#' @param posterior_cutoff Posterior probability cutoff (default 0.8).
#' @return A named list with `distances` (numeric vector of inter-class
#'   distances) and `plots` (list of ggplot objects).
discretize_bimodal_no_refit <- function(expr_obj, ec_range = 2:10, df_name,
                                        output_dir = ".",
                                        posterior_cutoff = 0.8) {
  plots <- list()
  distances <- list()
  indx <- 1

  for (n_ec in ec_range) {
    expr_obj <- get_mixture_expr_class_bimodals_senzaFIT(
      expr_obj, NCLASS = n_ec, ncor = 2,
      posterior.cutoff = posterior_cutoff
    )
    saveRDS(expr_obj, file.path(output_dir,
                                paste0("expressionObj_bim", n_ec, "EC_NF_", df_name, ".rds")))

    discretized_matrix <- build_discretized_matrix(expr_obj)
    saveRDS(discretized_matrix, file.path(output_dir,
                                          paste0("discretized_exprMatr_bim", n_ec, "EC_NF_", df_name, ".rds")))

    summary_df <- summarize_ec_populations(expr_obj)

    for_distance <- subset(summary_df, class != "NE")
    distance <- max(for_distance$mean) - min(for_distance$mean)
    distances <- c(distances, distance)

    plots[[indx]] <- plot_ec_distribution(summary_df, title = "")
    indx <- indx + 1
  }

  return(list(distances = unlist(distances), plots = plots))
}


# --- EC Population Summary and Plotting ---------------------------------------

#' Summarize expression class populations across samples
#'
#' @param expr_obj Expression object containing `expr_class` list.
#' @return A data.frame with columns: class (factor), mean, sd.
summarize_ec_populations <- function(expr_obj) {
  class_popul <- ldply(expr_obj$expr_class, function(x) {
    return(table(x$expr_class))
  })
  class_popul_summary <- data.frame(
    class = factor(
      colnames(class_popul)[2:ncol(class_popul)],
      levels = colnames(class_popul)[2:ncol(class_popul)]
    ),
    mean = colMeans(class_popul[, 2:ncol(class_popul)]),
    sd = colSds(as.matrix(class_popul[, 2:ncol(class_popul)]))
  )
  return(class_popul_summary)
}


#' Plot expression class distribution (bar chart with error bars)
#'
#' @param summary_df Data.frame from summarize_ec_populations.
#' @param title Plot title (default: "Number of genes per class - bimodal
#'   cells").
#' @param exclude_ne Logical; exclude the NE (not expressed) class (default
#'   TRUE).
#' @return A ggplot object.
plot_ec_distribution <- function(summary_df,
                                 title = "Number of genes per class - bimodal cells",
                                 exclude_ne = TRUE) {
  if (exclude_ne) {
    summary_df <- subset(summary_df, class != "NE")
  }
  ggplot(summary_df, aes(x = factor(class), y = mean)) +
    geom_bar(stat = "identity", color = "black",
             position = position_dodge(), fill = "orange3") +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                  width = 0.2, position = position_dodge(0.9)) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 14, angle = 90)) +
    xlab("") +
    ggtitle(title)
}


#' Compute inter-class distance from EC population summary
#'
#' Distance is defined as max(mean) - min(mean) across non-NE classes.
#'
#' @param summary_df Data.frame from summarize_ec_populations.
#' @return Numeric distance value.
compute_ec_distance <- function(summary_df) {
  for_distance <- subset(summary_df, class != "NE")
  distance <- max(for_distance$mean) - min(for_distance$mean)
  return(distance)
}


#' Summarize and plot bimodal EC distributions from expression object files
#'
#' Reads expression object RDS files, summarizes EC populations, computes
#' distances, and generates bar plots.
#'
#' @param input_dir Directory containing expressionObj_bi*.rds files.
#' @param pattern Glob pattern for expression object files (default
#'   "expressionObj_bi").
#' @return A named list with `plots` (list of ggplot objects) and `distances`
#'   (numeric vector).
summarize_bimodal_ec_from_files <- function(input_dir, pattern = "expressionObj_bi") {
  f <- list.files(path = input_dir, recursive = FALSE,
                  pattern = pattern, full.names = TRUE)
  plots <- list()
  distances <- list()
  indx <- 1

  for (g in f) {
    expr_obj <- readRDS(g)
    summary_df <- summarize_ec_populations(expr_obj)
    distance <- compute_ec_distance(summary_df)
    distances <- c(distances, distance)
    plots[[indx]] <- plot_ec_distribution(summary_df)
    indx <- indx + 1
  }

  return(list(plots = plots, distances = unlist(distances)))
}


# --- UMAP and ARI Evaluation -------------------------------------------------

#' Compute UMAP embeddings and ARI scores from discretized matrices
#'
#' For each discretized expression matrix file, computes a UMAP embedding,
#' clusters with k-means, and evaluates agreement with known annotations
#' using the Adjusted Rand Index (ARI).
#'
#' @param input_dir Directory containing discretized_exprMatr_bim*.rds files.
#' @param annotation Data.frame of cell annotations with columns: sampleID,
#'   cell_type, neoplastic.
#' @param pattern Glob pattern for discretized matrix files (default
#'   "discretized_exprMatr_bim").
#' @param regex_pattern Regex to extract the name from the file path.
#' @param seed Random seed for UMAP (default 51294).
#' @param n_neighbors UMAP n_neighbors parameter (default 50).
#' @param save_umap Logical; save UMAP coordinates as RDS (default TRUE).
#' @param save_plots Logical; save UMAP plots as PDF (default TRUE).
#' @return A data.frame with columns: ARI_cell_type, ARI_neoplastic, nclasses.
compute_umap_ari <- function(input_dir, annotation,
                             pattern = "discretized_exprMatr_bim",
                             regex_pattern = NULL,
                             seed = 51294,
                             n_neighbors = 50,
                             save_umap = TRUE,
                             save_plots = TRUE) {
  f <- list.files(path = input_dir, recursive = FALSE,
                  pattern = pattern, full.names = TRUE)
  ARIS <- list()

  for (g in f) {
    name <- tools::file_path_sans_ext(basename(g))
    mat <- readRDS(g)
    input_umap <- t(mat[, 2:ncol(mat)])

    set.seed(seed)
    umap_df <- umap(input_umap, n_neighbors = n_neighbors,
                    learning_rate = 0.5, init = "spectral", n_components = 2)
    colnames(umap_df) <- c("UMAP1", "UMAP2")

    if (save_umap) {
      saveRDS(umap_df, file.path(input_dir, paste0("umap_", name, ".rds")))
    }

    labels_2 <- kmeans(umap_df, centers = 2)
    labels_7 <- kmeans(umap_df, centers = 7)

    color <- subset(annotation, sampleID %in% rownames(input_umap))
    color <- color[order(match(color$sampleID, rownames(input_umap))), ]

    ari <- c(
      adjustedRandIndex(color$cell_type, labels_7$cluster),
      adjustedRandIndex(color$neoplastic, labels_2$cluster)
    )
    ARIS <- c(ARIS, list(ari))

    if (save_plots) {
      p1 <- ggplot(as.data.frame(umap_df),
                    aes(x = UMAP1, y = UMAP2, color = color$cell_type)) +
        geom_point() + theme_void()
      p4 <- ggplot(as.data.frame(umap_df),
                    aes(x = UMAP1, y = UMAP2,
                        color = factor(labels_7$cluster))) +
        geom_point() + theme_void() + scale_color_brewer(palette = "Set2")
      p2 <- ggplot(as.data.frame(umap_df),
                    aes(x = UMAP1, y = UMAP2, color = color$neoplastic)) +
        geom_point() + theme_void()
      p3 <- ggplot(as.data.frame(umap_df),
                    aes(x = UMAP1, y = UMAP2,
                        color = factor(labels_2$cluster))) +
        geom_point() + theme_void() + scale_color_brewer(palette = "Set2")

      pdf(file.path(input_dir, paste0("umap_", name, ".pdf")))
      grid.arrange(p1, p4, p2, p3)
      dev.off()
    }
  }

  df <- data.frame(matrix(unlist(ARIS), ncol = 2, byrow = TRUE))
  colnames(df) <- c("ARI_cell_type", "ARI_neoplastic")
  df$nclasses <- seq_along(f) + 1
  return(df)
}


# --- Cross-Dataset Distance Comparison ----------------------------------------

#' Plot inter-class distances across datasets and EC configurations
#'
#' @param distances_list Named list of numeric distance vectors, one per
#'   dataset.
#' @param ec_labels Character vector of EC labels (e.g., "2ECs", "3ECs", ...).
#' @param output_file Path for saving the output PDF.
#' @param proportions Optional data.frame with bimodal proportions per dataset.
#'   Must have columns: data, variabl, value.
#' @param color_palette Named character vector of colors per dataset.
#' @return Invisibly returns the ggplot object.
plot_cross_dataset_distances <- function(distances_list, ec_labels,
                                         output_file = NULL,
                                         proportions = NULL,
                                         color_palette = c(
                                           gbm = "#88CCEE",
                                           prostate = "#CC6677",
                                           development = "#DDCC77",
                                           tonsil = "#44AA99"
                                         )) {
  distances <- as.data.frame(distances_list)
  distances$type <- ec_labels

  for_plot <- subset(reshape2::melt(distances, id.vars = "type"), type != "2ECs")

  if (!is.null(proportions)) {
    for (i in seq_len(nrow(for_plot))) {
      for_plot$prop_bim[i] <- proportions[
        which(proportions$data == for_plot$variable[i] &
                proportions$variabl == "bimodals"), "value"
      ]
    }
    p <- ggplot(for_plot) +
      geom_point(aes(x = factor(type, levels = ec_labels),
                      y = abs(value), group = variable,
                      color = variable, size = prop_bim), alpha = 0.80) +
      geom_boxplot(aes(x = factor(type, levels = ec_labels),
                        y = abs(value)), alpha = 0.5) +
      theme_minimal() +
      theme(panel.grid.major.x = element_blank()) +
      xlab("") + ylab("Abs distance") +
      scale_color_manual(values = color_palette)
  } else {
    p <- ggplot(for_plot) +
      geom_line(aes(x = type, y = abs(value), group = variable,
                     color = variable)) +
      theme_minimal() +
      scale_color_manual(values = color_palette)
  }

  if (!is.null(output_file)) {
    pdf(output_file, width = 5, height = 3)
    print(p)
    dev.off()
  }

  invisible(p)
}

# =============================================================================
# Title: Explore Model Selection Results
# Description: Aggregates and visualizes Gaussian mixture model selection
#   results across multiple single-cell datasets. Produces bar charts of
#   unimodal/bimodal cell proportions and per-cell expression density plots.
# =============================================================================

# --- Load Packages -----------------------------------------------------------
suppressWarnings(suppressMessages(library(scRNAseqRtools)))
suppressWarnings(suppressMessages(library(SingleCellExperiment)))

# --- Source Scripts -----------------------------------------------------------
source("Scripts/01_preprocessing_FMM_component_analysis_internal_boot-2.R")
source("../GSECA/Scripts/config.R")

# --- Configuration -----------------------------------------------------------
path_results <- "Results/all_datasets/whole_transcriptome"
results_dir_pattern <- "whole_transcriptome"

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

# --- Parameters --------------------------------------------------------------
assay_var <- "logcounts"

# --- Load Data ---------------------------------------------------------------
path_selection <- list.files("Results",
                             pattern = "ParameterSuggestions_boot10.rds$",
                             full.names = TRUE,
                             recursive = TRUE)
path_selection <- grep(results_dir_pattern, path_selection, value = TRUE)
names(path_selection) <- gsub(
  paste0("Results\\/(.*)\\/", results_dir_pattern, "\\/.*"), "\\1",
  path_selection
)

selection <- lapply(path_selection, readRDS)

# --- Visualize Model Selection -----------------------------------------------
assignments <- lapply(names(selection), function(x) {
  y <- data.frame(dataset = x, prop.table(table(selection[[x]]$mfs_model)))
  colnames(y)[2:3] <- c("model", "proportion")
  levels(y$model) <- gsub("^1$", "unimodal", levels(y$model))
  levels(y$model) <- gsub("^2$", "bimodal", levels(y$model))
  y$proportion <- round(100 * y$proportion, 2)
  return(y)
})
assignments <- do.call(rbind.data.frame, assignments)

passignments <- ggplot(assignments, aes(x = dataset, y = proportion, fill = model)) +
  geom_col(position = "dodge", width = 0.6) +
  theme_bw() + my_theme_2 +
  ylab("Proportion of cells [%]") +
  scale_fill_manual(values = RColorBrewer::brewer.pal(6, "Greens")[c(3, 5)]) +
  theme(legend.key.size = unit(4, "mm"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  geom_label(aes(label = proportion), show.legend = FALSE, size = 2, nudge_y = 2)

outfile <- file.path(path_results, "assignments.pdf")
message(" -- writing to: ", outfile)
pdf(file = outfile, paper = "a4", width = unit(2.5, "cm"), height = unit(4, "cm"))
print(passignments)
dev.off()

# --- Visualize Distributions -------------------------------------------------
path_sce <- list.files("Results",
                       pattern = "sce.rds$",
                       full.names = TRUE,
                       recursive = TRUE)
sce <- lapply(path_sce, readRDS)
names(sce) <- gsub("Results\\/(.*)\\/sce.rds", "\\1", path_sce)

m <- lapply(names(sce), function(x) {
  m_x <- assay(sce[[x]], assay_var)
  n_cells_x <- ncol(m_x)
  m_x <- melt(m_x)
  m_x <- m_x[m_x$value > 0, ]
  colnames(m_x) <- c("gene_id", "sample", "value")
  m_x$dataset <- paste0(x, " [ n. of cells = ", n_cells_x, " ]")
  return(m_x)
})
m <- do.call(rbind.data.frame, m)

pdensities <- ggplot(m, aes(x = value, group = sample, col = dataset)) +
  facet_wrap(~dataset, ncol = 1, scales = "free_y") +
  geom_density(alpha = 0.3, size = 0.1, show.legend = FALSE) +
  theme_bw() + my_theme +
  xlab("logNormCounts [ > 0 ]") +
  ylab("Density") +
  scale_color_aaas()

outfile <- file.path(path_results, "densities.pdf")
message(" -- writing to: ", outfile)
pdf(file = outfile, paper = "a4", width = unit(4, "cm"), height = unit(10, "cm"))
print(pdensities)
dev.off()

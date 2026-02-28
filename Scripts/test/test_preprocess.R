# =============================================================================
# Title: Preprocess Single-Cell Datasets
# Description: OSCA Bioconductor preprocessing workflow for single-cell
#   RNA-seq count matrices. Performs quality control with adaptive MAD-based
#   thresholds, filters low-quality cells, and applies scran/scater
#   normalization to produce log-normalized counts.
# =============================================================================

# --- Command-Line Arguments --------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
dataset <- as.character(args[1])

# --- Load Packages -----------------------------------------------------------
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
suppressWarnings(suppressMessages(library(scater)))
suppressWarnings(suppressMessages(library(scran)))

# --- Configuration -----------------------------------------------------------
path_counts <- list.files("Datasets",
                          pattern = paste0(dataset, ".*count.*"),
                          full.names = TRUE)
outdir <- file.path("Results", dataset)

if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# --- Parameters --------------------------------------------------------------
discard_var <- "discard_adaptive_th"
metadata_features <- "dataset"

# --- Read Count Matrix -------------------------------------------------------
if (grepl(".rds$", path_counts)) {
  counts <- readRDS(path_counts)
} else if (grepl(".txt", path_counts)) {
  counts <- read.delim(path_counts, sep = "\t")
} else if (grepl(".csv", path_counts)) {
  counts <- read.csv(path_counts, header = TRUE)
}

if (is.null(rownames(counts))) {
  rownames(counts) <- counts[, 1]
  counts <- counts[, -1]
}

# --- Create SingleCellExperiment Object --------------------------------------
sce <- SingleCellExperiment::SingleCellExperiment(
  assays = list(counts = as.matrix(counts))
)
sce$dataset <- dataset

# --- Quality Control and Filtering -------------------------------------------
# Remove genes with zero counts across all cells
all_0_idx <- which(rowSums(counts(sce)) == 0)
if (length(all_0_idx) != 0) sce <- sce[-all_0_idx, ]

# Adaptive thresholds: identify cells that are outliers for QC metrics,
# based on the median absolute deviation (MAD) from the median value
# of each metric across all cells
is_mito <- grepl("^mt-|^MT-", rownames(sce))
names(is_mito) <- rownames(sce)
qc_df <- scater::perCellQCMetrics(sce, subsets = list(Mito = is_mito))
sce <- scater::addPerCellQC(sce, subsets = list(Mito = is_mito))

adaptive_th_df <- scater::quickPerCellQC(
  qc_df,
  percent_subsets = c("subsets_Mito_percent", "percent_top_50")
)
colnames(adaptive_th_df) <- gsub("discard", "discard_adaptive_th",
                                 colnames(adaptive_th_df))
discard_adaptive_th_df_stats <- colSums(as.matrix(adaptive_th_df))
colData(sce) <- cbind.DataFrame(colData(sce), adaptive_th_df)

# --- Discard Low-Quality Cells -----------------------------------------------
sce$discard <- sce[[discard_var]]
table(sce$discard)
sce <- sce[, !sce$discard]

# --- Normalize ---------------------------------------------------------------
sce <- scran::computeSumFactors(sce)
sce <- scater::logNormCounts(sce)

# --- Save --------------------------------------------------------------------
outfile <- file.path(outdir, "sce.rds")
saveRDS(sce, file = outfile)

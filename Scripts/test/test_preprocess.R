# Preprocess datasets ---
# OSCA Bioconductor preprocessing workflow
args <- commandArgs(trailingOnly = T)
dataset <- as.character(args[1])
# 0. Resources ----
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
suppressWarnings(suppressMessages(library(scater)))
suppressWarnings(suppressMessages(library(scran)))

# paths ---
path_counts <- list.files("Datasets", pattern = paste0(dataset,".*count.*"), full.names = T)
outdir <- paste0("Results/",dataset)

if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

# parameters ---
discard_var <- "discard_adaptive_th"
metadata_features <- "dataset"

# 1. Read ----
if(grepl(".rds$",path_counts)) {
  counts <- readRDS(path_counts)
} else if(grepl(".txt",path_counts)) {
  counts <- read.delim(path_counts, sep = "\t")
} else if(grepl(".csv",path_counts)) {
  counts <- read.csv(path_counts, header = T)
}
if(is.null(rownames(counts))) {
  rownames(counts) <- counts[,1]
  counts <- counts[,-1]
}
# Create SingleCellExperiment object ---
sce <- SingleCellExperiment::SingleCellExperiment(assays=list(counts=as.matrix(counts)))
sce$dataset <- dataset
# 2. QC/Filtering ---- 
# remove zero count genes in all cells
all_0_idx <- which(rowSums(counts(sce))==0)
if(length(all_0_idx)!=0) sce <- sce[-all_0_idx,]

# Level 2: Adaptive thresholds ---
# Identify cells that are outliers for the various QC metrics,
# based on the median absolute deviation (MAD)
# Use as primary or additional filter (if shallow filter on fixed thresholds) to discard/mark cells
# from the median value of each metric across all cells
is.mito <- grepl("^mt-|^MT-",rownames(sce))
names(is.mito) <- rownames(sce)
qc_df <- scater::perCellQCMetrics(sce, subsets=list(Mito=is.mito))
sce   <- scater::addPerCellQC(sce, subsets=list(Mito=is.mito))

adaptive_th_df <- scater::quickPerCellQC(qc_df, percent_subsets = c("subsets_Mito_percent","percent_top_50"))
colnames(adaptive_th_df) <- gsub("discard","discard_adaptive_th",colnames(adaptive_th_df))
discard_adaptive_th_df_stats <- colSums(as.matrix(adaptive_th_df))
colData(sce) <- cbind.DataFrame(colData(sce),adaptive_th_df)

# Discard ---
sce$discard <- sce[[discard_var]]
table(sce$discard)
sce <- sce[,!sce$discard]

# 3. Normalize ----
sce <- scran::computeSumFactors(sce)
sce <- scater::logNormCounts(sce)

# 4. Save ----
outfile <- paste0(outdir,"/sce.rds")
saveRDS(sce, file = outfile)

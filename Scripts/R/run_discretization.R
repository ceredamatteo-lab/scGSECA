#!/usr/bin/env Rscript
# =============================================================================
# Run Gene Expression Class Discretization
# =============================================================================
#
# Discretizes gene expression values into expression classes (NE, LE, ME,
# HE1-HE4) using Gaussian Mixture Models. Cells are split into unimodal and
# bimodal groups based on preprocessing suggestions, then discretized
# independently using the appropriate model.
#
# Usage:
#   Rscript run_discretization.R DATASET SUGGESTION OUTDIR NCPU [FILTER_THR]
#
# Arguments:
#   DATASET    - Path to the expression matrix RDS file (genes x cells).
#   SUGGESTION - Path to the preprocessing suggestions RDS file.
#   OUTDIR     - Output directory for discretized matrices.
#   NCPU       - Number of parallel cores.
#   FILTER_THR - (Optional) Expression threshold for filtering.
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_discretization.R DATASET SUGGESTION OUTDIR NCPU [FILTER_THR]"

if (length(args) < 4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

DATASET    <- args[1]
SUGGESTION <- args[2]
OUTDIR     <- args[3]
NCPU       <- args[4]
FILTER_THR <- args[5]

# --- Source Dependencies -----------------------------------------------------

source("Scripts/R/scGSECA_general_config.R")
source("Scripts/R/scGSECA_unimodal_config.R")
source("Scripts/R/scGSECA_bimodal_config.R")

# --- Configuration -----------------------------------------------------------

NCLASS     <- 7
nclass_uni <- paste0("Class", NCLASS, "_gaussian")
nclass_bi  <- paste0("Class", NCLASS, "_bimodals")

# --- Discretize Data ---------------------------------------------------------

start.time <- Sys.time()
dataset_name <- basename(dirname(DATASET))
message(" Dataset: ", dataset_name)

if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

# Read expression matrix
M <- readRDS(DATASET)
if (!is.na(FILTER_THR) && FILTER_THR != "NA" &&
    !is.null(FILTER_THR) && FILTER_THR != "NULL") {
  M[M < FILTER_THR] <- 0
}
M <- M[, colSums(is.na(M)) == 0]

# Read preprocessing suggestions and split by model type
suggestions <- readRDS(SUGGESTION)
suggestions <- suggestions[order(match(suggestions$sampleID, colnames(M)[2:ncol(M)])), ]

unimodals <- subset(suggestions, mfs_model == 1)$sampleID
bimodals  <- subset(suggestions, mfs_model == 2)$sampleID

# --- Unimodal Cells ----------------------------------------------------------

if (length(unimodals) != 0) {
  message("Discretize UNIMODAL EXPRESSION PROFILES")

  M_uni <- M[, c("ensembl_gene_id", unimodals)]

  expr_uni <- get_expression_dataset(
    M = M_uni,
    L = rep("CASE", ncol(M_uni) - 1),
    gene_symbol = "ensembl_gene_id",
    annot = NULL
  )

  expr_class_uni <- get_mixture_expr_class_gaussian(
    expr_uni, nClass = nclass_uni, ncor = NCPU
  )
  saveRDS(expr_class_uni, paste0(OUTDIR, "/expression_obj_uni", NCLASS, "EC.rds"))

  discretized_matrix_uni <- get_discretized_matrix(expr_class = expr_class_uni)
  saveRDS(discretized_matrix_uni, paste0(OUTDIR, "/discretized_mat_uni", NCLASS, "EC.rds"))
}

# --- Bimodal Cells ------------------------------------------------------------

if (length(bimodals) != 0) {
  message("Discretize BIMODAL EXPRESSION PROFILES")

  M_bi <- M[, c("ensembl_gene_id", bimodals)]

  sugg_bi <- subset(suggestions, sampleID %in% bimodals)
  sugg_bi <- sugg_bi[order(match(sugg_bi$sampleID, colnames(M_bi)[2:ncol(M_bi)])), ]
  sugg_bi <- split(as.data.frame(sugg_bi), seq(nrow(sugg_bi)))

  expr_bi <- get_expression_dataset(
    M = M_bi,
    L = rep("CASE", ncol(M_bi) - 1),
    gene_symbol = "ensembl_gene_id",
    annot = NULL
  )

  expr_class_bi <- get_mixture_expr_class_bimodals(
    expr_bi, sugg_bi, nClass = nclass_bi, ncor = NCPU
  )
  saveRDS(expr_class_bi, paste0(OUTDIR, "/expression_obj_bi", NCLASS, "EC.rds"))

  discretized_matrix_bi <- get_discretized_matrix(expr_class = expr_class_bi)
  saveRDS(discretized_matrix_bi, paste0(OUTDIR, "/discretized_mat_bi", NCLASS, "EC.rds"))
}

# --- Combine and Save --------------------------------------------------------

if (length(unimodals) != 0) {
  # Pad unimodal stats to match bimodal columns
  expr_class_uni$mixture_model$mean2   <- NA
  expr_class_uni$mixture_model$st2     <- NA
  expr_class_uni$mixture_model$lambda2 <- NA

  expr_class <- list(
    expr_class    = c(expr_class_uni$expr_class, expr_class_bi$expr_class),
    mixture_model = rbind.data.frame(
      expr_class_uni$mixture_model[, colnames(expr_class_bi$mixture_model)],
      expr_class_bi$mixture_model
    )
  )
} else {
  expr_class <- expr_class_bi
}

saveRDS(expr_class, paste0(OUTDIR, "/expression_obj_", NCLASS, "EC.rds"))

# Combined discretized matrix
if (length(unimodals) != 0) {
  nm_idx <- rownames(discretized_matrix_uni)
  discretized_matrix <- cbind(
    discretized_matrix_uni[nm_idx, ],
    discretized_matrix_bi[nm_idx, ]
  )
} else {
  discretized_matrix <- discretized_matrix_bi
}

saveRDS(discretized_matrix, paste0(OUTDIR, "/discretized_mat_", NCLASS, "EC.rds"))

# --- Save Elapsed Time -------------------------------------------------------

end.time <- Sys.time()
time.taken <- end.time - start.time

time_df <- data.frame(
  dataset    = dataset_name,
  time_taken = paste0(round(as.numeric(time.taken), 4), attr(time.taken, "units"))
)

write.table(
  time_df,
  file      = paste0(OUTDIR, "/time_taken.txt"),
  row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE
)

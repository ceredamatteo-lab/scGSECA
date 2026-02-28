#!/usr/bin/env Rscript
# =============================================================================
# Run GSECA with Empirical P-Value and Success Rate Estimation
# =============================================================================
#
# Performs scGSECA analysis with bootstrapping procedures:
#   - Empirical p-value: Estimated by label permutation.
#   - Success Rate (SR): Robustness to sample size via balanced subsampling.
#
# Usage:
#   Rscript run_gseca_nsim.R EXPRESSION METADATA FEATURE GENESET OUTPUT NCPU NSIM
#
# Arguments:
#   EXPRESSION - Path to the expression object RDS file.
#   METADATA   - Path to the metadata TSV file.
#   FEATURE    - Column name in metadata to use as contrast variable.
#   GENESET    - Path to the gene set file (.gmt or .rds).
#   OUTPUT     - Output path (RDS file or directory).
#   NCPU       - Number of parallel cores.
#   NSIM       - Number of bootstrap iterations.
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "run_gseca_nsim.R EXPRESSION METADATA FEATURE GENESET OUTPUT NCPU NSIM"

if (length(args) < 7) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

EXPRESSION <- args[1]
METADATA   <- args[2]
FEATURE    <- args[3]
GENESET    <- args[4]
OUTPUT     <- args[5]
NCPU       <- args[6]
nsim       <- args[7]

EMPIRICAL <- TRUE
BOOTSTRP  <- TRUE

# --- Source Dependencies -----------------------------------------------------

source("Scripts/R/scGSECA_general_config.R")

# --- Read Input Data ---------------------------------------------------------

message(" -- reading: ", EXPRESSION)
expr <- readRDS(EXPRESSION)

message(" -- reading: ", METADATA)
metadata <- read.delim(METADATA)

message(" -- reading: ", GENESET)
if (grepl("\\.gmt$", GENESET)) {
  geneset <- read.gmt.file(GENESET)
} else if (grepl("\\.rds$", GENESET)) {
  geneset <- readRDS(GENESET)
}

geneset <- prepare_pl(geneset, expr$expr_class[[1]])

# --- Set Contrast Labels (1 vs rest) -----------------------------------------

contrast_labels <- list()
contrast_features <- unique(metadata[, FEATURE])

if (length(contrast_features) == 2) {
  contrast_features <- contrast_features[2]
}

for (i in contrast_features) {
  L <- metadata[, FEATURE]
  names(L) <- metadata[, "Sample"]
  L[which(L == i)] <- "CASE"
  L[which(L != "CASE")] <- "CNTR"
  contrast_labels[[i]] <- L
}

iphen <- c("CASE", "CNTR")

# --- Run GSECA with Bootstrapping --------------------------------------------

contrast_res <- list()

for (i in names(contrast_labels)) {
  message(" -- processing: ", i)
  expr$mixture_model$type <- contrast_labels[[i]][expr$mixture_model$SampleID]
  gcr   <- new_gene_class_representation(r = expr, pl = geneset, correction = "fdr")
  gseca <- GSECA(pl = geneset, gcr, correction = "fdr")

  gseca$p.emp <- NA
  gseca$sr <- NA

  if (EMPIRICAL) {
    message(" [*] Empirical P-Value estimation ...")
    gseca_emp <- GSECA.Bootstrap.empirical(
      expr, gseca, pl = geneset, NSIM = nsim, nc = NCPU
    )
    gseca$p.emp <- gseca_emp$p.emp[match(gseca$gene_set, gseca_emp$gene_set)]
  }

  if (BOOTSTRP) {
    message("[*] Success Rate for sample size ...")
    gseca_boot <- GSECA.Bootstrap.sample_size(
      expr, gseca, pl = geneset, phen = iphen, NSIM = nsim, nc = NCPU
    )
    if (!is.null(gseca_boot)) {
      gseca$sr <- gseca_boot$success_rate[match(gseca$gene_set, gseca_boot$gene_set)]
    }
  }

  gseca$gene_set <- fix_names(gseca$gene_set)

  res <- unique(subset(gseca, sig)[, c("gene_set", "AS")])
  res <- res[order(res$AS), ]
  contrast_res[[i]] <- list(gcr = gcr, gseca = gseca, res = res)
}

# --- Save Results ------------------------------------------------------------

gs_nm <- gsub("\\.(gmt|rds)$|", "", basename(GENESET))
gs_nm <- gsub("\\.", "_", gs_nm)

if (grepl("\\.rds$", OUTPUT)) {
  outfile <- OUTPUT
} else {
  outfile <- paste0(OUTPUT, "/contrast_res.", gs_nm, ".",
                    gsub("\\.", "_", FEATURE), "_nsim", nsim, ".rds")
}

message(" -- saving results to: ", outfile)
saveRDS(contrast_res, file = outfile)

# ============================================================================
# Run GSA Competitor Methods -- Type I Error, Pre-Computed Scores
# ============================================================================
#
# Description:
#   Type I error assessment using pre-computed enrichment score matrices.
#   Loads previously saved AUCell, UCell, GSVA, and ssGSEA score matrices
#   from OUTDIR and performs differential testing between two null groups
#   ("one" and "two") using both limma (lmFit + eBayes) and Wilcoxon
#   rank-sum tests. No score computation is done here; only statistical
#   testing on existing results.
#
# Usage:
#   Rscript run_GSA_errI_noAlterations.R <NCORES> <DATADIR> <OUTDIR> <PL_NAME>
#
# Arguments:
#   NCORES   Number of parallel cores (reserved for future use)
#   DATADIR  Directory containing input data (TPM_proteincoding.rds,
#            signatures, metadata.txt)
#   OUTDIR   Directory containing pre-computed score matrices and receiving
#            differential testing results
#   PL_NAME  Filename (with leading slash) for the signature pathway list
#            within DATADIR (e.g., /pl.rds)
#
# ============================================================================

# --- Command-Line Arguments --------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

usage <- "run_GSA_errI_noAlterations.R NCORES DATADIR OUTDIR PL_NAME"

if (length(args) < 4) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# --- Libraries ---------------------------------------------------------------

library(AUCell)
library(UCell)
library(dplyr)
library(GSVA)
library(limma)

# --- Parse Arguments ---------------------------------------------------------

NCORES  <- as.numeric(args[1])
DATADIR <- args[2]
OUTDIR  <- args[3]
PL_NAME <- args[4]

# --- Load Data ---------------------------------------------------------------

exp.mat    <- readRDS(paste0(DATADIR, "/TPM_proteincoding.rds"))
signatures <- readRDS(paste0(DATADIR, PL_NAME))
m          <- exp.mat[, 2:ncol(exp.mat)]

metadata <- read.delim(paste0(DATADIR, "/metadata.txt"))
metadata$metadata_features <- factor(
  metadata$metadata_features,
  levels = c("one", "two")
)
mod <- model.matrix(~ 1 + metadata$metadata_features)

sim_name <- tail(unlist(strsplit(DATADIR, "/")), n = 1)

# --- AUCell ------------------------------------------------------------------

set.seed(123)

AUC <- readRDS(paste0(OUTDIR, "/AUCell_", sim_name, ".rds"))

fit <- lmFit(AUC, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", number = Inf)
saveRDS(tt, paste0(OUTDIR, "/AUCell_enrichments_lmFit_", sim_name, ".rds"))

# Wilcoxon test for AUCell
w <- apply(AUC, 1, function(g) {
  fc <- mean(g[grepl("one", metadata$metadata_features)]) /
    mean(g[grepl("two", metadata$metadata_features)])
  p <- wilcox.test(
    x = g[grepl("one", metadata$metadata_features)],
    y = g[grepl("two", metadata$metadata_features)],
    paired = FALSE
  )
  return(list(fc, p$p.value))
})

res <- do.call(rbind.data.frame, w)
colnames(res) <- c("AUC", "p.value")
res$p.adj <- p.adjust(res$p.value, "BH")

saveRDS(res, paste0(OUTDIR, "/AUCell_enrichments_wilcox_", sim_name, ".rds"))

# --- UCell -------------------------------------------------------------------

set.seed(123)

u.scores <- readRDS(paste0(OUTDIR, "/UCell_", sim_name, ".rds"))

fit <- lmFit(u.scores, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", number = Inf)
saveRDS(tt, paste0(OUTDIR, "/UCell_enrichments_lmFit_", sim_name, ".rds"))

# Wilcoxon test for UCell
w <- apply(u.scores, 1, function(g) {
  fc <- mean(g[grepl("one", metadata$metadata_features)]) /
    mean(g[grepl("two", metadata$metadata_features)])
  p <- wilcox.test(
    x = g[grepl("one", metadata$metadata_features)],
    y = g[grepl("two", metadata$metadata_features)],
    paired = FALSE
  )
  return(list(fc, p$p.value))
})

res <- do.call(rbind.data.frame, w)
colnames(res) <- c("UCell", "p.value")
res$p.adj <- p.adjust(res$p.value, "BH")

saveRDS(res, paste0(OUTDIR, "/UCell_enrichments_wilcox_", sim_name, ".rds"))

# --- GSVA --------------------------------------------------------------------

set.seed(123)

gsva.es <- readRDS(paste0(OUTDIR, "/GSVA_", sim_name, ".rds"))

fit <- lmFit(gsva.es, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", number = Inf)
saveRDS(tt, paste0(OUTDIR, "/GSVA_enrichments_lmFit_", sim_name, ".rds"))

# --- ssGSEA ------------------------------------------------------------------

set.seed(123)

ssgsea.es <- readRDS(paste0(OUTDIR, "/ssGSEA_", sim_name, ".rds"))

fit <- lmFit(ssgsea.es, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", number = Inf)
saveRDS(tt, paste0(OUTDIR, "/ssGSEA_enrichments_lmFit_", sim_name, ".rds"))

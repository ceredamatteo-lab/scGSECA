# ============================================================================
# Run Gene Set Analysis (GSA) Competitor Methods -- Type I Error Assessment
# ============================================================================
#
# Description:
#   Runs benchmark GSA methods (AUCell, UCell, GSVA, ssGSEA) for type I error
#   rate estimation. Data are split into two groups ("one" and "two") with no
#   true differential signal. For each method, enrichment scores are computed,
#   then tested using both limma (lmFit + eBayes) and Wilcoxon rank-sum tests.
#   All results (unfiltered) are saved to assess false positive rates.
#
# Usage:
#   Rscript run_GSA_errI.R <NCORES> <DATADIR> <OUTDIR>
#
# Arguments:
#   NCORES   Number of parallel cores
#   DATADIR  Directory containing input data (TPM_proteincoding.rds, pl.rds,
#            metadata.txt)
#   OUTDIR   Directory for output results
#
# ============================================================================

# --- Command-Line Arguments --------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

usage <- "run_GSA_errI.R NCORES DATADIR OUTDIR"

if (length(args) < 2) {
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

# --- Load Data ---------------------------------------------------------------

exp.mat    <- readRDS(paste0(DATADIR, "/TPM_proteincoding.rds"))
signatures <- readRDS(paste0(DATADIR, "/pl.rds"))
m          <- exp.mat[, 2:ncol(exp.mat)]

metadata <- read.delim(paste0(DATADIR, "/metadata.txt"))
metadata$metadata_features <- factor(
  metadata$metadata_features,
  levels = c("one", "two")
)
mod <- model.matrix(~ 1 + metadata$metadata_features)

sim_name <- tail(unlist(strsplit(DATADIR, "/")), n = 1)

# --- AUCell ------------------------------------------------------------------

start_time <- Sys.time()

set.seed(123)
cells_rankings <- AUCell_buildRankings(
  as.matrix(m), nCores = NCORES, plotStats = FALSE
)
cells_AUC <- AUCell_calcAUC(signatures, cells_rankings)
AUC <- getAUC(cells_AUC)

saveRDS(AUC, paste0(OUTDIR, "/AUCell_", sim_name, ".rds"))

fit <- lmFit(AUC, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", p.value = 0.01)
saveRDS(tt, paste0(OUTDIR, "/AUCell_enrichments_lmFit_", sim_name, ".rds"))

end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df <- data.frame(
  dataset    = sim_name,
  time_taken = paste0(round(as.numeric(time_taken), 4), attr(time_taken, "units"))
)

write.table(
  time_df,
  file      = paste0(OUTDIR, "/time_taken_AUCell.txt"),
  row.names = FALSE,
  col.names = TRUE,
  sep       = "\t",
  quote     = FALSE
)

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
res <- subset(res, p.adj <= 0.01)

saveRDS(res, paste0(OUTDIR, "/AUCell_enrichments_wilcox_", sim_name, ".rds"))

# --- UCell -------------------------------------------------------------------

start_time <- Sys.time()

set.seed(123)
u.scores <- ScoreSignatures_UCell(m, features = signatures, ncores = NCORES)
u.scores <- t(u.scores)

saveRDS(u.scores, paste0(OUTDIR, "/UCell_", sim_name, ".rds"))

fit <- lmFit(u.scores, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", p.value = 0.01)
saveRDS(tt, paste0(OUTDIR, "/UCell_enrichments_lmFit_", sim_name, ".rds"))

end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df <- data.frame(
  dataset    = sim_name,
  time_taken = paste0(round(as.numeric(time_taken), 4), attr(time_taken, "units"))
)

write.table(
  time_df,
  file      = paste0(OUTDIR, "/time_taken_UCell.txt"),
  row.names = FALSE,
  col.names = TRUE,
  sep       = "\t",
  quote     = FALSE
)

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
res <- subset(res, p.adj <= 0.01)

saveRDS(res, paste0(OUTDIR, "/UCell_enrichments_wilcox_", sim_name, ".rds"))

# --- GSVA --------------------------------------------------------------------

start_time <- Sys.time()

set.seed(123)
gsva.es <- gsva(
  as.matrix(log2(m + 0.0001)), signatures,
  verbose = FALSE, parallel.sz = NCORES
)
saveRDS(gsva.es, paste0(OUTDIR, "/GSVA_", sim_name, ".rds"))

fit <- lmFit(gsva.es, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", p.value = 0.01)
saveRDS(tt, paste0(OUTDIR, "/GSVA_enrichments_lmFit_", sim_name, ".rds"))

end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df <- data.frame(
  dataset    = sim_name,
  time_taken = paste0(round(as.numeric(time_taken), 4), attr(time_taken, "units"))
)

write.table(
  time_df,
  file      = paste0(OUTDIR, "/time_taken_GSVA.txt"),
  row.names = FALSE,
  col.names = TRUE,
  sep       = "\t",
  quote     = FALSE
)

# --- ssGSEA ------------------------------------------------------------------

start_time <- Sys.time()

set.seed(123)
ssgsea.es <- gsva(
  as.matrix(log2(m + 0.0001)), signatures,
  method = "ssgsea", verbose = FALSE, parallel.sz = NCORES
)
saveRDS(ssgsea.es, paste0(OUTDIR, "/ssGSEA_", sim_name, ".rds"))

fit <- lmFit(ssgsea.es, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = "BH", p.value = 0.01)
saveRDS(tt, paste0(OUTDIR, "/ssGSEA_enrichments_lmFit_", sim_name, ".rds"))

end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df <- data.frame(
  dataset    = sim_name,
  time_taken = paste0(round(as.numeric(time_taken), 4), attr(time_taken, "units"))
)

write.table(
  time_df,
  file      = paste0(OUTDIR, "/time_taken_ssGSEA.txt"),
  row.names = FALSE,
  col.names = TRUE,
  sep       = "\t",
  quote     = FALSE
)

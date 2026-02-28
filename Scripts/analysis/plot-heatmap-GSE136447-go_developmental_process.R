# ============================================================================
# Plot heatmap of scGSECA results - GO Developmental Process
#
# Generates a heatmap of AS (Aggregated Score) values from scGSECA results
# for the GO Developmental Process gene set collection on GSE136447.
# Applies Jenks natural breaks to select significant gene sets, then
# overlays expression direction (group vs rest) as colored circles.
# ============================================================================

# --- Configuration ----------------------------------------------------------

gs_name <- "go_developmental_process"

results_dir <- file.path("Results", "GSE136447", "protein_coding")
datasets_dir <- file.path("Datasets", "GSE136447")

RESULTS <- file.path(results_dir,
                     paste0("contrast_res.", gs_name, ".cell_type_ch1.rds"))

expression_file <- file.path(datasets_dir, "TPM_proteincoding.rds")
metadata_file   <- file.path(datasets_dir, "metadata.txt")
geneset_file    <- file.path(datasets_dir, paste0(gs_name, ".rds"))

metadata_feature <- "cell.type.ch1"
NTOP <- 10
AS_THRESHOLD <- 0.01

# --- Libraries --------------------------------------------------------------

library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(plyr)
library(BAMMtools)

# --- Helper functions: Jenks natural breaks ---------------------------------

find.jenks <- function(x) {
  d <- getJenksBreaks(-log10(x$cumulative), 3, subset = NULL)[2]
  point <- subset(x, -log10(x$cumulative) <= d)[1, "combination"]
  return(point)
}

find.jenks_Splits <- function(x, n, k) {
  d <- getJenksBreaks(-log10(x$cumulative), n, subset = NULL)[k]
  point <- subset(x, -log10(x$cumulative) <= d)[1, "combination"]
  return(point)
}

# --- Load scGSECA results ---------------------------------------------------

contrast_res <- readRDS(RESULTS)
gs <- readRDS(geneset_file)

# --- Apply Jenks breaks (unfiltered) ----------------------------------------

RES <- list()

for (i in 1:length(contrast_res)) {
  message(names(contrast_res)[i])
  res <- unique(contrast_res[[i]]$gseca[, c("gene_set", "AS")])
  res <- res[order(res$AS), ]
  res$combination <- 1:nrow(res)
  res$AS2 <- res$AS + 0.0000000001
  res$cumulative <- cumsum(res$AS2)

  ngs <- ifelse(max(res$combination) >= 500,
                yes = max(res$combination), no = 500)
  message("ngs: ", ngs)

  relevant_results2 <- find.jenks_Splits(
    res, n = as.integer(ngs / 500) + 2, k = as.integer(ngs / 500) + 1
  )
  message("n relevant GSs: ", relevant_results2)

  plot(res$combination, -log10(res$cumulative),
       main = names(contrast_res)[i])
  abline(v = as.integer(relevant_results2), col = "blue")

  res <- res[1:as.integer(relevant_results2), ]
  MAX_jenks <- max(res$AS)
  message("max AS: ", MAX_jenks)

  RES[[i]] <- list("RES" = res, "MAX_jenks" = MAX_jenks)
}

# --- Apply Jenks breaks (filtered by AS threshold) --------------------------

RES_filter <- list()

for (i in 1:length(contrast_res)) {
  message(names(contrast_res)[i])
  res <- unique(contrast_res[[i]]$gseca[, c("gene_set", "AS")])
  res <- res[order(res$AS), ]
  res$combination <- 1:nrow(res)
  res$AS2 <- res$AS + 0.0000000001
  res$cumulative <- cumsum(res$AS2)
  res <- subset(res, AS <= AS_THRESHOLD)

  ngs <- ifelse(max(res$combination) >= 500,
                yes = max(res$combination), no = 500)
  message("ngs: ", ngs)

  relevant_results2 <- find.jenks_Splits(
    res, n = as.integer(ngs / 500) + 2, k = as.integer(ngs / 500) + 1
  )
  message("n relevant GSs: ", relevant_results2)

  plot(res$combination, -log10(res$cumulative),
       main = names(contrast_res)[i])
  abline(v = as.integer(relevant_results2), col = "blue")

  res <- res[1:as.integer(relevant_results2), ]
  MAX_jenks <- max(res$AS)
  message("max AS: ", MAX_jenks)

  RES_filter[[i]] <- list("RES" = res, "MAX_jenks" = MAX_jenks)
}

# --- Build AS matrix for heatmap --------------------------------------------

to_plot <- lapply(RES_filter, function(x) head(x$RES[, 1:2], n = NTOP))
names(to_plot) <- names(contrast_res)
to_plot_m <- melt(to_plot)

nm_rows <- unique(to_plot_m$gene_set)
nm_cols <- unique(to_plot_m$L1)

m <- matrix(data = NA,
            nrow = length(nm_rows),
            ncol = length(nm_cols),
            dimnames = list(nm_rows, nm_cols))

for (i in nm_rows) {
  for (j in nm_cols) {
    message(" -- ", i, " - ", j)
    m_ij <- to_plot_m[which(to_plot_m$gene_set == i &
                              to_plot_m$L1 == j), "value"]
    if (length(m_ij) != 0) m[i, j] <- m_ij
  }
}

# --- Compute expression direction (group vs rest) ---------------------------

m_cluster <- m
m_cluster[is.na(m_cluster)] <- max(m_cluster, na.rm = TRUE) + 0.00000001

expression <- readRDS(expression_file)
metadata <- read.delim(metadata_file)

genesets <- lapply(gs, function(set) {
  set <- bitr(set, fromType = "ALIAS", toType = c("ENSEMBL"),
              OrgDb = org.Hs.eg.db)
  set$ENSEMBL
})

cumulative_expr <- ldply(genesets, function(x) {
  colSums(expression[which(expression$ensembl_gene_id %in% x),
                     2:ncol(expression)])
})
rownames(cumulative_expr) <- cumulative_expr$.id
cumulative_expr$.id <- NULL

# group vs rest: >0 means higher in group, <0 means higher in rest
alt_dir <- list()
for (i in unique(metadata[, metadata_feature])) {
  cidx_case <- metadata[which(metadata[, metadata_feature] == i), "Sample"]
  cidx_rest <- metadata[which(metadata[, metadata_feature] != i), "Sample"]
  alt_dir[[i]] <- apply(cumulative_expr[, cidx_case], 1, median) -
    apply(cumulative_expr[, cidx_rest], 1, median)
}
alt_dir <- do.call(cbind.data.frame, alt_dir)

gs_names <- toupper(rownames(m_cluster))
gs_names <- gsub(" ", "_", gs_names)

alt_dir_plot <- alt_dir[rownames(alt_dir) %in% gs_names, ]
alt_dir_plot <- alt_dir_plot[order(match(rownames(alt_dir_plot), gs_names)), ]

# --- Heatmap ----------------------------------------------------------------

col_fun <- circlize::colorRamp2(c(-1, 1), c("#f18f01", "#0cce6b"))

rownames(m_cluster) <- gsub("^GO\\_", "", rownames(m_cluster))
rownames(m_cluster) <- gsub("\\_", " ", rownames(m_cluster))
rownames(m_cluster) <- gsub("(\\w)(\\w*)", "\\U\\1\\L\\2",
                            rownames(m_cluster), perl = TRUE)

h <- Heatmap(
  m_cluster,
  col = colorRamp2(
    c(0, 1.688e-12, max(m_cluster, na.rm = TRUE) + 0.00000001),
    colors = c("#0d00a4", "#4361ee", "white")
  ),
  cluster_rows = TRUE,
  cluster_column_slices = TRUE,
  cluster_columns = FALSE,
  row_split = 7,
  show_row_dend = FALSE,
  row_title = NULL,
  row_names_gp = gpar(fontsize = 6),
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 6),
  width = ncol(m_cluster) * unit(5, "mm"),
  height = nrow(m_cluster) * unit(5, "mm"),
  column_names_rot = 45,
  border = TRUE,
  na_col = "white",
  name = "AS",
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (m_cluster[i, j] < max(m_cluster, na.rm = TRUE)) {
      grid.circle(
        x = x, y = y,
        r = (abs(alt_dir_plot[i, j]) / max(abs(alt_dir_plot)))^(1 / 4) *
          min(unit.c(width, height)),
        gp = gpar(fill = col_fun(sign(alt_dir_plot[i, j])), col = NA)
      )
    }
  },
  column_title = "GO: Developmental Process",
  column_title_gp = gpar(fontsize = 8)
)

# --- Save PDF ---------------------------------------------------------------

outfile <- file.path(results_dir,
                     paste0("contrast_res.", gs_name,
                            ".cell_type_ch1.AS_direction.heatmap.pdf"))
message(" -- saving to: ", outfile)
pdf(file = outfile, paper = "a4", height = unit(8, "cm"),
    width = unit(5, "cm"))
draw(h)
dev.off()

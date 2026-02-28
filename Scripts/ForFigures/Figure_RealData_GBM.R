# =============================================================================
# Figure_RealData_GBM.R
#
# Generate publication figures for the glioblastoma (GBM) real data analysis
# (GSE84465). Produces t-SNE plots, EC maps, GSA heatmaps with text-mining
# annotations comparing scGSECA against standard enrichment methods.
# =============================================================================

library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(reshape2)
library(stringr)
library(RColorBrewer)

# --- Configuration -----------------------------------------------------------

data_dir   <- "data/GSE84465"
kegg_dir   <- "KEGG"
figure_dir <- "figures/GBM"

tpm_file      <- file.path(data_dir, "TPM_proteincoding.rds")
metadata_file <- file.path(data_dir, "metadata.txt")

contrast_res_file <- file.path(kegg_dir,
  "contrast_res.cereda_158_KEGG.metadata_features.rds")

text_mining_dir <- file.path(kegg_dir, "text_mining")

# --- t-SNE Panel -------------------------------------------------------------

tpm <- readRDS(tpm_file)
meta <- read.delim(metadata_file)

set.seed(51294)
seu <- Seurat::CreateSeuratObject(counts = as.matrix(tpm[, 2:ncol(tpm)]))
seu@assays$RNA@data <- log(x = as.matrix(tpm[, 2:ncol(tpm)]) + 1)

seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
all_genes <- rownames(seu)
seu <- ScaleData(seu, features = all_genes)
seu <- RunPCA(seu, features = VariableFeatures(object = seu))
seu <- RunTSNE(seu, dims = 1:15)

all(colnames(seu) == meta$Sample)
meta <- meta[order(match(meta$Sample, colnames(seu))), ]
seu@meta.data <- cbind(seu@meta.data, meta)

pdf(file.path(figure_dir, "gbm_tsne_seurat.pdf"), width = 6, height = 4)
DimPlot(seu, reduction = "tsne", group.by = "metadata_features") +
  scale_color_manual(values = c("#00A362", "#001a70")) +
  labs(color = "phenotype")
dev.off()

# --- EC Maps -----------------------------------------------------------------

source("./Scripts/R/scGSECA_general_config.R")
source("./Scripts/R/jenks.R")
source("./Scripts/R/scGSECA_filterResults_visualizeMultipleComparisons.R")

# EC map -- top 5
RESULTS <- readRDS(contrast_res_file)

reduced <- selectAGS(RESULTS, method = "Jenks")
plotResults_scGSECAcomparisons(reduced, NTOP = 5)

input <- subset(RESULTS$Neoplastic$gseca,
  gene_set %in% reduced$results$Neoplastic$gene_set)
input$p.emp <- NA
input$sr <- NA

pdf(file.path(figure_dir, "ECmap_gbm_neoVSnormal_top5.pdf"),
    width = 7, height = 4)
GSECA.ECmap(input, p_adj = 0.1, AS = 1, pemp = 0.01, SR = 0.7, toprank = 5)
dev.off()

# EC map -- all selected gene sets
RESULTS <- readRDS(contrast_res_file)

reduced <- selectAGS(RESULTS, method = "Jenks")
plotResults_scGSECAcomparisons(reduced, NTOP = NULL)

input <- subset(RESULTS$Neoplastic$gseca,
  gene_set %in% reduced$results$Neoplastic$gene_set)
input$p.emp <- NA
input$sr <- NA

pdf(file.path(figure_dir, "ECmap_gbm_neoVSnormal_ALL.pdf"),
    width = 7, height = 7)
GSECA.ECmap(input, p_adj = 0.1, AS = 1, pemp = 0.01, SR = 0.7)
dev.off()

# --- GSA + Text-Mining Panel -------------------------------------------------
# --- Collect GSA Results (Heatmaps) ------------------------------------------

out_dir <- getwd()

lf <- list.files(path = paste0("./", kegg_dir), pattern = "enrich",
                 full.names = TRUE, recursive = TRUE)
lf <- lf[grepl("lmFit", lf)]
lf <- lf[grepl("_GSE84465", lf)]
lf <- lf[!(grepl("cell_type", lf))]

for (i in lf) {
  name <- sapply(strsplit(i, split = "/"), tail, 1)
  name <- gsub("_GSE84465.rds", "", name)

  NTOP <- 20
  res <- readRDS(i)

  to_plot <- data.frame(geneset = c("fake_geneset"))

  for (comp in seq_along(res)) {
    if (nrow(res[[comp]]) == 0) next
    rownames(res[[comp]]) <- gsub("_UCell", "", rownames(res[[comp]]))
    res[[comp]]$gene_set <- rownames(res[[comp]])
    to_plot <- merge(to_plot, res[[comp]][, c("gene_set", "adj.P.Val")],
                     by.x = "geneset", by.y = "gene_set", all = TRUE)
    colnames(to_plot)[ncol(to_plot)] <- names(res)[comp]
  }

  rownames(to_plot) <- to_plot$geneset
  if (length(rownames(to_plot)) != 1) {
    saveRDS(to_plot, paste0(out_dir, "/", kegg_dir, "/heatmap_", name, ".rds"))

    o <- data.matrix(to_plot)
    oo <- matrix(o[, 2:ncol(o)], nrow = nrow(o),
                 dimnames = list(rownames(o), colnames(o)[2:ncol(o)]))

    pdf(paste0(out_dir, "/", kegg_dir, "/heatmap_", name, ".pdf"),
        width = 13, height = 23)
    print(Heatmap(
      matrix = oo,
      name = name,
      col = colorRamp2(
        breaks = seq(0, 0.015, length.out = 4),
        colors = rev(brewer.pal(9, "Blues")[c(2, 4, 5, 9)])
      ),
      row_names_side = "left",
      na_col = "white",
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 6),
      width = ncol(as.data.frame(oo)) * unit(5, "mm"),
      height = nrow(as.data.frame(oo)) * unit(5, "mm"),
      border = TRUE
    ))
    dev.off()
    rm(to_plot)
  }
}

# --- Collect Top-N P-Values --------------------------------------------------

lf <- list.files(path = paste0("./", kegg_dir), pattern = "enrich",
                 full.names = TRUE, recursive = TRUE)
lf <- lf[grepl("lmFit", lf)]
lf <- lf[grepl("_GSE84465", lf)]
lf <- lf[!(grepl("cell_type", lf))]

top_GSA_list <- list()
j <- 1
for (i in lf) {
  name <- sapply(strsplit(i, split = "/"), tail, 1)
  name <- gsub("_GSE84465.rds", "", name)

  NTOP <- 10
  res <- readRDS(i)

  to_plot <- data.frame(geneset = c("fake_geneset"))

  for (comp in seq_along(res)) {
    if (nrow(res[[comp]]) == 0) next
    rownames(res[[comp]]) <- gsub("_UCell", "", rownames(res[[comp]]))
    res[[comp]]$gene_set <- rownames(res[[comp]])
    res[[comp]] <- res[[comp]][order(res[[comp]]$P.Value), ]
    to_plot <- merge(to_plot, res[[comp]][1:NTOP, c("gene_set", "P.Value")],
                     by.x = "geneset", by.y = "gene_set", all = TRUE)
    colnames(to_plot)[ncol(to_plot)] <- name
  }

  top_GSA_list[[j]] <- as.data.frame(to_plot)
  j <- j + 1
}

top_GSA_list <- lapply(top_GSA_list, function(x) {
  x <- x[order(x[, 2]), ]
})

# Collapse results into a single data.frame
pval_df_results <- Reduce(
  function(x, y) merge(x, y, by = "geneset", all = TRUE),
  top_GSA_list
)

# --- Add scGSECA Results -----------------------------------------------------

NTOP <- 10
contrast_res <- readRDS(contrast_res_file)

to_plot <- lapply(contrast_res, function(x) head(x$res, n = NTOP))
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
    m_ij <- to_plot_m[which(to_plot_m$gene_set == i & to_plot_m$L1 == j), "value"]
    if (length(m_ij) != 0) m[i, j] <- m_ij
  }
}

m <- as.data.frame(m)
m$geneset <- rownames(m)

pval_df_results <- Reduce(
  function(x, y) merge(x, y, by = "geneset", all = TRUE),
  list(m, pval_df_results)
)

rownames(pval_df_results) <- pval_df_results$geneset
pval_df_results$geneset <- NULL

# --- Collect All Results for Row Ordering ------------------------------------

# GSA results (full, not top-N)
lf <- list.files(path = paste0("./", kegg_dir), pattern = "enrich",
                 full.names = TRUE, recursive = TRUE)
lf <- lf[grepl("lmFit", lf)]
lf <- lf[grepl("_GSE84465", lf)]
lf <- lf[!(grepl("cell_type", lf))]

GSAtot <- list()
j <- 1
for (i in lf) {
  name <- sapply(strsplit(i, split = "/"), tail, 1)
  name <- gsub("_GSE84465.rds", "", name)

  res <- readRDS(i)

  to_plot <- data.frame(geneset = c("fake_geneset"))

  for (comp in seq_along(res)) {
    if (nrow(res[[comp]]) == 0) next
    rownames(res[[comp]]) <- gsub("_UCell", "", rownames(res[[comp]]))
    res[[comp]]$gene_set <- rownames(res[[comp]])
    res[[comp]] <- res[[comp]][order(res[[comp]]$P.Value), ]
    to_plot <- merge(to_plot, res[[comp]][, c("gene_set", "P.Value")],
                     by.x = "geneset", by.y = "gene_set", all = TRUE)
    colnames(to_plot)[ncol(to_plot)] <- name
  }

  GSAtot[[j]] <- as.data.frame(to_plot)
  j <- j + 1
}

GSAtot <- lapply(GSAtot, function(x) {
  x <- x[order(x[, 2]), ]
})

# scGSECA results (full)
contrast_res <- readRDS(contrast_res_file)

to_plot <- lapply(contrast_res, function(x) head(x$res, n = Inf))
to_plot_m <- melt(to_plot)
nm_rows <- unique(to_plot_m$gene_set)
nm_cols <- unique(to_plot_m$L1)
mall <- matrix(data = NA,
               nrow = length(nm_rows),
               ncol = length(nm_cols),
               dimnames = list(nm_rows, nm_cols))

for (i in nm_rows) {
  for (j in nm_cols) {
    message(" -- ", i, " - ", j)
    m_ij <- to_plot_m[which(to_plot_m$gene_set == i & to_plot_m$L1 == j), "value"]
    if (length(m_ij) != 0) m[i, j] <- m_ij
  }
}

mall <- as.data.frame(mall)
mall$geneset <- rownames(mall)

# --- Build Ranking Matrix and Row Order --------------------------------------

ranking <- pval_df_results
ranking$Neoplastic <- match(rownames(pval_df_results), rownames(mall))
ranking$AUCell_enrichments_lmFit <- match(rownames(pval_df_results),
                                          GSAtot[[1]]$geneset)
ranking$GSVA_enrichments_lmFit <- match(rownames(pval_df_results),
                                        GSAtot[[2]]$geneset)
ranking$ssGSEA_enrichments_lmFit <- match(rownames(pval_df_results),
                                          GSAtot[[3]]$geneset)
ranking$UCell_enrichments_lmFit <- match(rownames(pval_df_results),
                                         GSAtot[[4]]$geneset)
colnames(ranking) <- c("scGSECA", "AUCell", "GSVA", "ssGSEA", "UCell")

ranking <- ranking[2:nrow(ranking), ]

hc <- hclust(dist(ranking))
row_order <- rownames(ranking)[rev(hc$order)]
row_order <- rev(row_order)

row_order_labels <- str_replace(row_order, "PATHWAY", "")
row_order_labels <- str_replace_all(row_order_labels, "_", " ")
row_order_labels <- str_replace_all(row_order_labels, "KEGG", "")
row_order_labels <- as.data.frame(row_order_labels)
row_order_labels$gstot <- row_order

# --- Text-Mining: Neoplastic + Pathways --------------------------------------

df <- read.csv(file.path(text_mining_dir,
  "text_mining_neoplastic_allpathwaysTop10_gbm.csv"))

text_mining <- df[, c(1, 4)]
pub_count <- merge(row_order_labels, text_mining,
                   by.x = "row_order_labels", by.y = "gs", all = TRUE)
pub_count <- pub_count[order(match(pub_count$gstot, row_order)), ]
colnames(pub_count)[3] <- "AGS+neoplastic"
pub_count$`AGS+neoplastic` <- cut(pub_count$`AGS+neoplastic`,
  breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = TRUE)

# --- Text-Mining: GBM + Neoplastic + Pathways --------------------------------

df_gbm_neo <- read.csv(file.path(text_mining_dir,
  "text_mining_neoplastic_gbm_allpathwaysTop10_gbm.csv"))

text_mining2 <- df_gbm_neo[, c(1, 4)]
pub_count2 <- merge(row_order_labels, text_mining2,
                    by.x = "row_order_labels", by.y = "gs", all = TRUE)
pub_count2 <- pub_count2[order(match(pub_count2$gstot, row_order)), ]
colnames(pub_count2)[3] <- "AGS+neoplastic+gbm"
pub_count2$`AGS+neoplastic+gbm` <- cut(pub_count2$`AGS+neoplastic+gbm`,
  breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = TRUE)

# --- Text-Mining: GBM + Pathways ---------------------------------------------

df_gbm <- read.csv(file.path(text_mining_dir,
  "text_mining_gbm_allpathwaysTop10_gbm.csv"))

text_mining3 <- df_gbm[, c(1, 4)]
pub_count3 <- merge(row_order_labels, text_mining3,
                    by.x = "row_order_labels", by.y = "gs", all = TRUE)
pub_count3 <- pub_count3[order(match(pub_count3$gstot, row_order)), ]
colnames(pub_count3)[3] <- "AGS+gbm"
pub_count3$`AGS+gbm` <- cut(pub_count3$`AGS+gbm`,
  breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = TRUE)

# --- Text-Mining: Brain + Neoplastic + Pathways ------------------------------

df_brain_neo <- read.csv(file.path(text_mining_dir,
  "text_mining_neoplastic_brain_allpathwaysTop10_gbm.csv"))

text_mining4 <- df_brain_neo[, c(1, 4)]
pub_count4 <- merge(row_order_labels, text_mining4,
                    by.x = "row_order_labels", by.y = "gs", all = TRUE)
pub_count4 <- pub_count4[order(match(pub_count4$gstot, row_order)), ]
colnames(pub_count4)[3] <- "AGS+brain+neoplastic"
pub_count4$`AGS+brain+neoplastic` <- cut(pub_count4$`AGS+brain+neoplastic`,
  breaks = c(1, 5, 15, 50, 200, 1400), include.lowest = TRUE)

# --- Merge All Text-Mining Annotations ---------------------------------------

pub_count <- merge(pub_count, pub_count2[, c(1, 3)],
                   by.x = "row_order_labels", by.y = "row_order_labels")
pub_count <- merge(pub_count, pub_count3[, c(1, 3)],
                   by.x = "row_order_labels", by.y = "row_order_labels")
pub_count <- merge(pub_count, pub_count4[, c(1, 3)],
                   by.x = "row_order_labels", by.y = "row_order_labels")

pub_count <- pub_count[order(match(pub_count$gstot, row_order)), ]

pub_count$`AGS+neoplastic` <- addNA(pub_count$`AGS+neoplastic`)
pub_count$`AGS+neoplastic+gbm` <- addNA(pub_count$`AGS+neoplastic+gbm`)
pub_count$`AGS+gbm` <- addNA(pub_count$`AGS+gbm`)
pub_count$`AGS+brain+neoplastic` <- addNA(pub_count$`AGS+brain+neoplastic`)

tm_levels <- c("[1,5]", "(5,15]", "(15,50]", "(50,200]", "(200,1.4e+03]", "0")
levels(pub_count$`AGS+neoplastic`) <- tm_levels
levels(pub_count$`AGS+neoplastic+gbm`) <- tm_levels
levels(pub_count$`AGS+gbm`) <- tm_levels
levels(pub_count$`AGS+brain+neoplastic`) <- tm_levels

# --- Final Heatmap: scGSECA vs GSA with Text-Mining --------------------------

tm_color_scale <- c(
  `0` = "white", `[1,5]` = "white", `(5,15]` = "#BFE6EE",
  `(15,50]` = "#64a4ce", `(50,200]` = "#1965a0",
  `(200,1.4e+03]` = "#000c33"
)

anno_text <- columnAnnotation(
  TM_NEO = pub_count$`AGS+neoplastic`,
  TM_GBM_NEO = pub_count$`AGS+neoplastic+gbm`,
  TM_GBM = pub_count$`AGS+gbm`,
  TM_BRAIN_NEO = pub_count$`AGS+brain+neoplastic`,
  col = list(
    TM_NEO = tm_color_scale,
    TM_GBM_NEO = tm_color_scale,
    TM_GBM = tm_color_scale,
    TM_BRAIN_NEO = tm_color_scale
  ),
  show_legend = c(TRUE, FALSE, FALSE, FALSE)
)

colfun <- circlize::colorRamp2(
  c(0, 10, 20, 50, max(ranking, na.rm = TRUE)),
  c("#d00000", "#e69919", "#b5e48c", "#d7e3fc", "white")
)

ranking <- ranking[order(match(rownames(ranking), row_order)), ]
heatmap_mat <- t(ranking)

pdf(file.path(figure_dir, "GBM_scGSECA_GSA_textmining.pdf"),
    height = 14, width = 20)
Heatmap(
  matrix = heatmap_mat,
  name = "GBM",
  col = colfun,
  row_names_side = "left",
  na_col = "white",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_names_side = "top",
  row_names_gp = gpar(fontsize = 8),
  column_names_gp = gpar(fontsize = 6),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      sprintf("%s", heatmap_mat[i, j]), x, y,
      gp = gpar(
        col = ifelse(heatmap_mat[i, j] <= 10, yes = "black", no = "#707576"),
        fontsize = 7
      )
    )
  },
  width = ncol(as.data.frame(heatmap_mat)) * unit(5, "mm"),
  height = nrow(as.data.frame(heatmap_mat)) * unit(5, "mm"),
  bottom_annotation = anno_text,
  heatmap_legend_param = list(
    col_fun = colfun, title = "Prop",
    at = c(0, 10, 20, 50, max(heatmap_mat, na.rm = TRUE))
  ),
  border = TRUE
)
dev.off()

#!/usr/bin/env Rscript
# =============================================================================
# Plot GSECA Results Heatmap
# =============================================================================
#
# Reads scGSECA contrast results and produces a heatmap showing either
# Association Scores or ranks for the top altered gene sets.
#
# Usage:
#   Rscript plot_results.R RESULTS [VARIABLE] [NTOP]
#
# Arguments:
#   RESULTS  - Path to the contrast results RDS file.
#   VARIABLE - (Optional) Variable to plot: "AS" or "rank" (default: "AS").
#   NTOP     - (Optional) Number of top gene sets to display (default: 10).
#
# =============================================================================

# --- Argument Parsing --------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
usage <- "plot_results.R RESULTS [VARIABLE] [NTOP]"

if (length(args) < 1 || length(args) > 3) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

RESULTS <- args[1]

if (length(args) >= 2) {
  VARIABLE <- as.character(args[2])
  if (!any(VARIABLE %in% c("AS", "rank"))) {
    message("[!] Invalid VARIABLE. Must be: AS, rank.")
    quit(save = "no", status = 0, runLast = TRUE)
  }
} else {
  VARIABLE <- "AS"
}

NTOP <- if (length(args) == 3) as.integer(args[3]) else 10

# --- Dependencies ------------------------------------------------------------

suppressWarnings(suppressMessages(library(ComplexHeatmap)))
suppressWarnings(suppressMessages(library(reshape2)))

# --- Color Palettes ----------------------------------------------------------

pal_analysis <- list(
  AS   = rev(RColorBrewer::brewer.pal(9, "Blues")),
  rank = rev(RColorBrewer::brewer.pal(9, "Oranges"))
)

# --- Read and Prepare Data ---------------------------------------------------

contrast_res <- readRDS(RESULTS)

to_plot <- lapply(contrast_res, function(x) head(x$res, n = NTOP))
to_plot <- lapply(to_plot, function(x) {
  x$rank <- 1:nrow(x)
  return(x)
})
to_plot_m <- melt(to_plot)

nm_rows <- unique(to_plot_m$gene_set)
nm_cols <- unique(to_plot_m$L1)
m <- matrix(
  data = NA, nrow = length(nm_rows), ncol = length(nm_cols),
  dimnames = list(nm_rows, nm_cols)
)

for (i in nm_rows) {
  for (j in nm_cols) {
    message(" -- ", i, " - ", j)
    m_ij <- to_plot_m[which(
      to_plot_m$gene_set == i & to_plot_m$L1 == j & to_plot_m$variable == VARIABLE
    ), "value"]
    if (length(m_ij) != 0) m[i, j] <- m_ij
  }
}

# --- Generate Heatmap --------------------------------------------------------

hm <- Heatmap(
  t(m),
  col = pal_analysis[[VARIABLE]],
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 8),
  column_names_gp = gpar(fontsize = 8),
  row_names_side = "left",
  border = TRUE,
  na_col = "white",
  name = VARIABLE,
  column_title = paste0("Top ", NTOP, " altered gene sets"),
  column_title_gp = gpar(fontsize = 8)
)

outfile <- gsub("\\.rds", paste0(".", VARIABLE, ".heatmap.pdf"), RESULTS)
message(" -- writing to: ", outfile)
pdf(file = outfile, paper = "a4r", width = unit(8, "cm"), height = unit(4, "cm"))
draw(hm)
dev.off()

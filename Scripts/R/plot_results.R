#!/usr/bin/env Rscript
#
# Plot results #
#
# 0. Resources ====
args <- commandArgs(trailingOnly = TRUE)

usage <- "plot_results.R RESULTS NTOP"

if(length(args)<1 || length(args)>2) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
RESULTS = args[1]
if(length(args)==2) {
  NTOP = as.integer(args[2])
  } else {
  NTOP = 10
}

# Packages
suppressWarnings(suppressMessages(library(ComplexHeatmap)))
suppressWarnings(suppressMessages(library(reshape2)))

# 1. Read results ====
contrast_res <- readRDS(RESULTS)

to_plot <- lapply(contrast_res, function(x) head(x$res, n=NTOP))
to_plot_m <- melt(to_plot)
nm_rows   <- unique(to_plot_m$gene_set)
nm_cols   <- unique(to_plot_m$L1)
m <- matrix(data = NA
            , nrow = length(nm_rows)
            , ncol = length(nm_cols)
            , dimnames = list(nm_rows,nm_cols))

for(i in nm_rows) {
  for(j in nm_cols) {
    message(" -- ", i, " - ", j)
    m_ij <- to_plot_m[which(to_plot_m$gene_set==i & to_plot_m$L1==j),"value"]
    if(length(m_ij)!=0) m[i,j] <- m_ij
  }
}

# 2. Plot heatmap ====
hm <- Heatmap(t(m)
        , col = rev(RColorBrewer::brewer.pal(9,"Blues")[c(3,4,5,7)])
        , cluster_rows = F
        , cluster_columns = F
        , row_names_gp = gpar(fontsize=8)
        , column_names_gp = gpar(fontsize=6)
        # , column_names_rot = 45
        , border = T
        , na_col = "white"
        , name = "AS"
        # , column_title = "KEGG - top 10 altered gene sets"
        , column_title_gp = gpar(fontsize=8))

outfile <- gsub("\\.rds",".heatmap.pdf",RESULTS)
message(" -- writing to: ", outfile)
pdf(file = outfile, paper = "a4r",width = unit(8,'cm'),height = unit(4,'cm'))
draw(hm)
dev.off()

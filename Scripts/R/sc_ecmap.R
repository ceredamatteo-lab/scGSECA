# scGSECA - EC map: one row per significant gene set, one column per expression class.
# Each cell shows a triangle pointing up (more of the set's gene-cell pairs in that class
# in X than in Y) or down (fewer), with its size proportional to |delta|. Side bars:
# -logAS / log(10) (strength of association) and the number of donors that agree
# with the overall direction in the class with the largest |delta|.
# Ported from GSECA.ECmap() in the bulk GSECA code. Requires sc_classes.R.

EC_COLOURS <- c(LE = "#2F356E", ME = "#EFE663", HE1 = "#EED394", HE2 = "#D9A75B",
                HE3 = "#C68968", HE4 = "#A04143")

sc_ecmap <- function(result, fdr = 0.05, top = 20, file = NULL, width = 7, height = NULL) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE))
    stop("sc_ecmap: the ComplexHeatmap package (Bioconductor) is required")
  pass <- result[!is.na(result$fdr) & result$fdr <= fdr, , drop = FALSE]
  if (nrow(pass) == 0) {
    message(sprintf("sc_ecmap: no gene set has FDR <= %g; nothing to draw", fdr))
    return(invisible(NULL))
  }
  pass <- pass[order(pass$logAS), , drop = FALSE]
  pass <- utils::head(pass, top)

  delta <- as.matrix(pass[, paste0("delta_", CLASS_NAMES), drop = FALSE])
  dimnames(delta) <- list(pass$set, CLASS_NAMES)
  agree <- as.matrix(pass[, paste0("agree_", CLASS_NAMES), drop = FALSE])
  main <- max.col(abs(delta), ties.method = "first")
  agree_main <- agree[cbind(seq_len(nrow(agree)), main)]
  scale <- max(abs(delta))
  if (scale == 0) scale <- 1

  strength <- -pass$logAS / log(10)
  right <- ComplexHeatmap::rowAnnotation(
    `-log10 AS` = ComplexHeatmap::anno_barplot(strength, gp = grid::gpar(fill = "grey40", col = NA)),
    `donors agreeing` = ComplexHeatmap::anno_barplot(agree_main, gp = grid::gpar(fill = "grey70", col = NA)),
    annotation_name_rot = 90, annotation_name_gp = grid::gpar(fontsize = 8))
  top_anno <- ComplexHeatmap::HeatmapAnnotation(
    class = CLASS_NAMES, col = list(class = EC_COLOURS), show_legend = FALSE,
    annotation_name_gp = grid::gpar(fontsize = 8))

  h <- ComplexHeatmap::Heatmap(
    delta, name = "delta", col = c("white", "white"), rect_gp = grid::gpar(col = "grey80", fill = NA),
    cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = FALSE,
    top_annotation = top_anno, right_annotation = right,
    row_names_gp = grid::gpar(fontsize = 8), column_names_gp = grid::gpar(fontsize = 8),
    cell_fun = function(j, i, x, y, w, hgt, fill) {
      d <- delta[i, j]
      if (d == 0) return(invisible(NULL))
      s <- 0.9 * sqrt(abs(d) / scale)             # area proportional to |delta|
      dir <- sign(d)
      grid::grid.polygon(
        x = x + w * s * c(-0.5, 0, 0.5),
        y = y + hgt * s * dir * c(-0.5, 0.5, -0.5),
        gp = grid::gpar(fill = if (dir > 0) "#B2182B" else "#2166AC", col = NA))
    })

  if (!is.null(file)) {
    if (is.null(height)) height <- 1.5 + 0.25 * nrow(delta)
    grDevices::pdf(file, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
    ComplexHeatmap::draw(h, column_title = sprintf("EC map: gene sets with FDR <= %g", fdr))
  }
  h
}

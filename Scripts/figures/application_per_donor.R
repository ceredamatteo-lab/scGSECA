# Per-donor shifts and class deltas for the example sets of the application figure.
#   Rscript Scripts/figures/application_per_donor.R <apps_dir> <hallmark_gmt> <out_csv>
args <- commandArgs(trailingOnly = TRUE)
source("Scripts/R/sc_classes.R")
gmt <- strsplit(readLines(args[2]), "\t")
sets <- setNames(lapply(gmt, function(l) l[-(1:2)]), sub("HALLMARK_", "", vapply(gmt, `[`, "", 1)))
cases <- list(c("segerstolpe", "alpha", "beta", "PANCREAS_BETA_CELLS"), c("islet", "alpha", "beta", "PANCREAS_BETA_CELLS"),
              c("pancreas", "alpha", "beta", "PANCREAS_BETA_CELLS"), c("interneuron", "DCX-", "DCX+", "E2F_TARGETS"),
              c("embryo", "CTBs", "STBs", "E2F_TARGETS"), c("gbm_immune", "core", "periphery", "OXIDATIVE_PHOSPHORYLATION"),
              c("interneuron", "DCX-", "DCX+", "KRAS_SIGNALING_UP"))
cls <- list(); out <- list()
for (cs in cases) {
  app <- cs[1]
  if (is.null(cls[[app]])) cls[[app]] <- assign_classes(readRDS(file.path(args[1], app, "tpm.rds")))
  k <- cls[[app]]; meta <- read.csv(file.path(args[1], app, "meta.csv")); g <- intersect(sets[[cs[4]]], rownames(k))
  for (d in unique(meta$donor)) {
    cx <- meta$cell[meta$donor == d & meta$group == cs[2]]; cy <- meta$cell[meta$donor == d & meta$group == cs[3]]
    if (length(cx) < 5 || length(cy) < 5) next
    tx <- tabulate(k[g, cx], 6); ty <- tabulate(k[g, cy], 6)
    out[[length(out) + 1]] <- data.frame(app = app, contrast = paste0(cs[2], "_vs_", cs[3]), set = cs[4], donor = d,
      n_x = length(cx), n_y = length(cy), shift = mean(k[g, cx]) - mean(k[g, cy]),
      t(setNames(tx / sum(tx) - ty / sum(ty), paste0("delta_", CLASS_NAMES))))
  }
}
write.csv(do.call(rbind, out), args[3], row.names = FALSE)

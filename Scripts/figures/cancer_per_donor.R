# Per-donor shifts and class deltas for the pre-stated positive controls of the cancer application figure:
# IFN-gamma response in tumour vs blood CD8 T cells (NSCLC, CRC, HCC) and EMT in HPCS vs AT2-like KP lung cells.
#   Rscript Scripts/figures/cancer_per_donor.R <apps_dir> <human_hallmark_gmt> <mouse_hallmark_gmt> <out_csv>
args <- commandArgs(trailingOnly = TRUE)
source("Scripts/R/sc_classes.R")
read_gmt <- function(f) { g <- strsplit(readLines(f), "\t"); setNames(lapply(g, function(l) l[-(1:2)]), sub("HALLMARK_", "", vapply(g, `[`, "", 1))) }
human <- read_gmt(args[2]); mouse <- read_gmt(args[3])
cases <- list(c("nsclc_cd8", "tumour", "blood", "INTERFERON_GAMMA_RESPONSE"),
              c("crc_cd8", "tumour", "blood", "INTERFERON_GAMMA_RESPONSE"),
              c("hcc_cd8", "tumor", "blood", "INTERFERON_GAMMA_RESPONSE"),
              c("kp_lung", "HPCS", "AT2_like", "EPITHELIAL_MESENCHYMAL_TRANSITION"))
out <- list()
for (cs in cases) {
  app <- cs[1]; sets <- if (startsWith(app, "kp_")) mouse else human
  k <- assign_classes(readRDS(file.path(args[1], app, "tpm.rds")))
  meta <- read.csv(file.path(args[1], app, "meta.csv")); g <- intersect(sets[[cs[4]]], rownames(k))
  for (d in unique(meta$donor)) {
    cx <- meta$cell[meta$donor == d & meta$group == cs[2]]; cy <- meta$cell[meta$donor == d & meta$group == cs[3]]
    if (length(cx) < 10 || length(cy) < 10) next          # the 10-cell floor that run_scgseca.R inputs were built with
    tx <- tabulate(k[g, cx], 6); ty <- tabulate(k[g, cy], 6)
    out[[length(out) + 1]] <- data.frame(app = app, contrast = paste0(cs[2], "_vs_", cs[3]), set = cs[4], donor = d,
      n_x = length(cx), n_y = length(cy), shift = mean(k[g, cx]) - mean(k[g, cy]),
      t(setNames(tx / sum(tx) - ty / sum(ty), paste0("delta_", CLASS_NAMES))))
  }
}
write.csv(do.call(rbind, out), args[4], row.names = FALSE)

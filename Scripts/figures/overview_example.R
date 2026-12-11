# Worked example for the method overview figure: GBM immune cells (GSE84465), tumour core (X)
# vs periphery (Y) within patients, five GO BP sets. Writes three CSVs for overview_figure.py.
#   Rscript Scripts/figures/overview_example.R <apps_input_dir> <gene_set_gmt> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
app <- file.path(args[1], "gbm_immune"); gmt_file <- args[2]; out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R")) source(f)
tpm <- readRDS(file.path(app, "tpm.rds")); meta <- read.csv(file.path(app, "meta.csv"))
k <- assign_classes(tpm)
gmt <- strsplit(readLines(gmt_file), "\t")
sets <- setNames(lapply(gmt, function(l) l[-(1:2)]), vapply(gmt, `[`, "", 1))
terms <- setNames(vapply(gmt, `[`, "", 2), names(sets))
pick <- c("GO:0006096", "GO:0001666", "GO:0019882", "GO:0006119", "GO:0061621")
cohort <- factor(setNames(meta$group, meta$cell), levels = c("periphery", "core"))
donor <- setNames(meta$donor, meta$cell)
res <- scgseca(k, cohort, sets[pick], donor, n_perm = 2000); res$term <- terms[res$set]
s <- intersect(sets[["GO:0006119"]], rownames(k))
core <- names(cohort)[cohort == "core"]; ne <- colSums(tpm[, core] > 0); cell1 <- core[which.min(abs(ne - median(ne)))]
write.csv(data.frame(gene = rownames(tpm), tpm = tpm[, cell1], class = k[, cell1], in_set = rownames(tpm) %in% s),
          file.path(out, "one_cell.csv"), row.names = FALSE)
cc <- t(apply(k[s, names(cohort)], 2, function(z) tabulate(z + 1, nbins = 7))); colnames(cc) <- c("none", CLASS_NAMES)
write.csv(data.frame(cell = rownames(cc), cohort = as.character(cohort[rownames(cc)]), donor = donor[rownames(cc)], cc),
          file.path(out, "oxphos_counts.csv"), row.names = FALSE)
write.csv(res, file.path(out, "res.csv"), row.names = FALSE)

# Validate the benchmark's UCell reimplementation against the Bioconductor UCell package.
#
# For every confirmatory case (same datasets, seeds, cells and implanted changes as
# run_benchmark.R), the per-cell set scores of UCell::ScoreSignatures_UCell (maxRank 1500,
# as in the reimplementation) replace the reimplemented scores in the same
# within-donor label-permutation test. Output: one row per case with the FPR and power of
#   ucell_pkg  (package scores)  and  ucell (reimplementation, recomputed here),
# and the median per-set correlation between the two score matrices.
#   Rscript Scripts/benchmark/validate_aucell.R --seeds 6:15 --out Results/confirm/ucell_validation.csv

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
out <- opt("out", "Results/confirm/ucell_validation.csv")
seeds <- eval(parse(text = opt("seeds", "6:15")))
datasets <- strsplit(opt("datasets", "pancreas,gbm,lawlor"), ",")[[1]]
data_dir <- opt("data", Sys.getenv("SCGSECA_BENCH_DATA", "~/data"))
for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R",
            "Scripts/benchmark/implant.R", "Scripts/benchmark/methods.R", "Scripts/benchmark/datasets.R",
            "Scripts/benchmark/decide.R")) source(f)
suppressPackageStartupMessages(library(UCell))

pkg_scores <- function(tpm, sets) {
  s <- ScoreSignatures_UCell(tpm, features = sets, maxRank = 1500, name = "", ncores = 1)
  t(s)[names(sets), colnames(tpm), drop = FALSE]
}
label_p <- function(score, case) {               # same two-sided within-donor label test as score_test()
  W <- perm_weights(case$cohort == "X", as.character(case$donor), n_perm_for(length(case$sets)))
  stat <- score %*% W
  (1 + rowSums(abs(stat[, -1, drop = FALSE]) >= abs(stat[, 1]) - 1e-12)) / (ncol(W))
}

grid <- rbind(expand.grid(scenario = c("null", "depth"), lfc = NA, stringsAsFactors = FALSE),
              expand.grid(scenario = ALTERATIONS, lfc = c(.25, .5, 1), stringsAsFactors = FALSE))
grid <- merge(grid, data.frame(set_size = c(25, 100)))
done <- if (file.exists(out)) unique(do.call(paste, utils::read.csv(out)[, c("dataset", "seed", "set_size", "scenario", "lfc")])) else character(0)

for (ds in datasets) {
  d <- load_dataset(ds, data_dir)
  pick <- with_seed(99L, unlist(lapply(split(names(d$donor), d$donor), function(z) sort(sample(z, min(40, length(z)))))))
  counts <- d$counts[, pick]; donor <- d$donor[pick]
  counts <- counts[rowSums(counts > 0) > 0, ]
  for (seed in seeds) for (g in seq_len(nrow(grid))) {
    sc <- grid$scenario[g]; lfc <- grid$lfc[g]; size <- grid$set_size[g]
    if (paste(ds, seed, size, sc, lfc) %in% done) next
    cs <- sorted_case(make_case(counts, donor, sc, if (is.na(lfc)) 0 else lfc, size, seed))
    tpm <- to_tpm(cs$counts, d$lengths)
    sets <- lapply(cs$sets, intersect, rownames(tpm))
    a_pkg <- pkg_scores(tpm, sets)
    contrib <- ucell_contrib(tpm)
    a_re <- (t(set_membership(rownames(contrib), sets)) / lengths(sets)) %*% contrib
    r <- vapply(names(sets), function(s) suppressWarnings(stats::cor(a_pkg[s, ], a_re[s, ])), numeric(1))
    alt <- cs$altered; nul <- setdiff(names(sets), alt)
    rows <- do.call(rbind, lapply(list(ucell_pkg = a_pkg, ucell = a_re), function(sc_mat) {
      p <- label_p(sc_mat, cs); fdr <- stats::p.adjust(p, "BH")
      data.frame(fpr = mean(p[nul] <= 0.05), power = if (length(alt)) mean(fdr[alt] <= 0.05) else NA_real_)
    }))
    rows <- cbind(dataset = ds, seed = seed, set_size = size, scenario = sc, lfc = lfc,
                  method = c("ucell_pkg", "ucell"), rows, median_cor = stats::median(r, na.rm = TRUE))
    utils::write.table(rows, out, sep = ",", row.names = FALSE, col.names = !file.exists(out), append = file.exists(out))
    message(sprintf("%s seed %d %s lfc %s size %d: cor %.4f", ds, seed, sc, lfc, size, stats::median(r, na.rm = TRUE)))
  }
}

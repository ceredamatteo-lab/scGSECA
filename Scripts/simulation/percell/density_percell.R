#!/usr/bin/env Rscript
# Per-cell expression densities, real vs simulated cells (input of Scripts/figures/percell_figure.py, panel a).
#   Rscript Scripts/simulation/percell/density_percell.R <fit_NAME.rds> <NAME> <density.csv>
# SCGSECA_BENCH_DATA must point to the dataset folder, as for realism_percell.R.
args <- commandArgs(trailingOnly = TRUE)
for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_mixture.R", "Scripts/benchmark/methods.R", "Scripts/benchmark/datasets.R",
            "Scripts/simulation/simulate.R", "Scripts/simulation/percell/simulate_percell.R")) source(f)
fit <- readRDS(args[1]); d <- load_dataset_typed(args[2])
nd <- length(unique(fit$cells$donor))
s <- simulate_percell(fit, nd, ceiling(nrow(fit$cells) / (2 * nd)), seed = 20261221)
one <- function(m, src) {
  y <- apply(m, 2, function(v) density(log2(v[v >= 1]), from = 0, to = 14, n = 141)$y)
  data.frame(source = src, x = seq(0, 14, length.out = 141), median = apply(y, 1, median),
             lo = apply(y, 1, quantile, .1), hi = apply(y, 1, quantile, .9))
}
write.csv(rbind(one(d$tpm[fit$pool, ], "real"), one(s$tpm, "simulated")), args[3], row.names = FALSE)

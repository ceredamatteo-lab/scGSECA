#!/usr/bin/env Rscript
# Fit simulator parameters to the three benchmark datasets and check realism (spec 2026-12-13).
#   Rscript Scripts/simulation/fit_datasets.R --data DIR --out Results/simulation/params
# Writes <out>/<dataset>.rds and <out>/realism.csv. The realism check simulates a null with the real number
# of donors and about the real cells per donor, and compares it with the real cells; it is reported, not
# used to refit (spec: no refitting toward any result).

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
data_dir <- opt("data", Sys.getenv("SCGSECA_BENCH_DATA", "~/data")); out <- opt("out", "Results/simulation/params")
for (f in c("Scripts/R/sc_classes.R", "Scripts/benchmark/datasets.R", "Scripts/benchmark/methods.R",
            "Scripts/simulation/fit.R", "Scripts/simulation/simulate.R")) source(f)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

summ <- function(counts, lengths, mu, label, ds) {
  det <- colSums(counts > 0); lib <- colSums(counts)
  tpm <- to_tpm(counts, lengths[rownames(counts)])
  tie <- apply(tpm, 2, function(v) { v <- v[v > 0]; mean(duplicated(v)) })
  dec <- cut(rank(mu[rownames(counts)], ties.method = "first"), 10, labels = FALSE)
  z <- tapply(rowMeans(counts == 0), dec, mean)
  data.frame(dataset = ds, source = label, cells = ncol(counts),
             det_q25 = stats::quantile(det, .25), det_median = stats::median(det), det_q75 = stats::quantile(det, .75),
             lib_q25 = stats::quantile(lib, .25), lib_median = stats::median(lib), lib_q75 = stats::quantile(lib, .75),
             tie_median = stats::median(tie), t(setNames(z, paste0("zero_dec", 1:10))), row.names = NULL)
}

rows <- list()
for (ds in c("pancreas", "gbm", "lawlor")) {
  d <- load_dataset(ds, data_dir)
  p <- fit_sim_params(d$counts, d$donor, d$lengths)
  saveRDS(p, file.path(out, paste0(ds, ".rds")))
  real <- d$counts[names(p$mu), ]
  n_donor <- length(unique(d$donor)); n_cell <- max(5, round(stats::median(table(d$donor)) / 2))
  sim <- simulate_counts(p, n_donor, n_cell, seed = 1)
  rows[[ds]] <- rbind(summ(real, p$lengths, p$mu, "real", ds), summ(sim$counts, p$lengths, p$mu, "simulated", ds))
  rows[[ds]]$sigma_d <- p$sigma_d; rows[[ds]]$tau <- p$tau; rows[[ds]]$median_drop <- stats::plogis(stats::median(p$drop_logit))
  rows[[ds]]$median_phi <- stats::median(p$phi); rows[[ds]]$pool <- length(p$pool)
  message(sprintf("%s: %d genes, pool %d, sigma_d %.3f, tau %.2f, median dropout %.2f", ds, length(p$mu), length(p$pool),
                  p$sigma_d, p$tau, stats::plogis(stats::median(p$drop_logit))))
}
r <- do.call(rbind, rows)
utils::write.csv(r, file.path(out, "realism.csv"), row.names = FALSE)
in_iqr <- sapply(split(r, r$dataset), function(x) {
  s <- x$det_median[x$source == "simulated"]; s >= x$det_q25[x$source == "real"] && s <= x$det_q75[x$source == "real"]
})
print(r[, c("dataset", "source", "cells", "det_q25", "det_median", "det_q75", "lib_median", "tie_median", "zero_dec1", "zero_dec5", "zero_dec10")], digits = 3)
cat("simulated median detected genes within the real IQR:", paste(names(in_iqr), in_iqr, collapse = "; "), "\n")

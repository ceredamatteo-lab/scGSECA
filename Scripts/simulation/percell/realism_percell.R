#!/usr/bin/env Rscript
# Per-cell study (spec 2026-12-20), realism gate: refit the per-cell mixture on simulated cells and compare
# with the real cells. Criteria: unimodal share within 5 percentage points; medians of mu1, mu2 within 0.25
# (log2) and of s1, s2, lambda within 10 %; median detected genes within 10 %; per type with >= 100 real cells,
# correlation of real and simulated q >= 0.9 (simulating as many cells as the real dataset). Also calibrates the detection-loss shift (X median detected genes -20 %).
#   Rscript Scripts/simulation/percell/realism_percell.R <out_dir> [cores] [datasets...]

realism_rows <- function(real, sim, min_q_cells = 100) {
  med <- function(f, v, b) stats::median(f$cells[[v]][f$cells$bimodal == b], na.rm = TRUE)
  rows <- list(
    c("unimodal_share", mean(!real$cells$bimodal), mean(!sim$cells$bimodal), 0.05, "abs"),
    c("mu1", med(real, "mu1", TRUE), med(sim, "mu1", TRUE), 0.25, "abs"),
    c("mu2", med(real, "mu2", TRUE), med(sim, "mu2", TRUE), 0.25, "abs"),
    c("s1", med(real, "s1", TRUE), med(sim, "s1", TRUE), 0.10, "rel"),
    c("s2", med(real, "s2", TRUE), med(sim, "s2", TRUE), 0.10, "rel"),
    c("lambda", med(real, "lambda", TRUE), med(sim, "lambda", TRUE), 0.10, "rel"),
    c("detected_genes", stats::median(real$detected), stats::median(sim$detected), 0.10, "rel"))
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- c("criterion", "real", "simulated", "tolerance", "kind")
  for (v in c("real", "simulated", "tolerance")) df[[v]] <- as.numeric(df[[v]])
  dev <- ifelse(df$kind == "abs", abs(df$simulated - df$real), abs(df$simulated / df$real - 1))
  df$pass <- !is.na(dev) & dev <= df$tolerance
  big <- names(which(table(real$cells$type) >= min_q_cells))      # q is too noisy to correlate in smaller types
  types <- intersect(intersect(rownames(real$q), rownames(sim$q)), big); g <- intersect(colnames(real$q), colnames(sim$q))
  qc <- vapply(types, function(t) stats::cor(real$q[t, g], sim$q[t, g]), numeric(1))
  rbind(df, data.frame(criterion = paste0("q_cor_", types), real = 1, simulated = qc, tolerance = 0.9,
                       kind = "min", pass = qc >= 0.9))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_mixture.R", "Scripts/benchmark/methods.R", "Scripts/benchmark/datasets.R",
              "Scripts/simulation/simulate.R", "Scripts/simulation/percell/fit_percell.R",
              "Scripts/simulation/percell/simulate_percell.R")) source(f)
  out <- args[1]; cores <- if (length(args) > 1) as.integer(args[2]) else 1L
  dss <- if (length(args) > 2) args[-(1:2)] else c("pancreas", "gbm", "lawlor")
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  all <- list()
  for (ds in dss) {
    d <- load_dataset_typed(ds)
    fitf <- file.path(out, paste0("fit_", ds, ".rds"))
    fit <- if (file.exists(fitf)) readRDS(fitf) else { f <- fit_percell(d$tpm, d$donor, d$type, cores); saveRDS(f, fitf); f }
    nd <- length(unique(fit$cells$donor)); nc <- ceiling(nrow(fit$cells) / (2 * nd))   # as many cells as the real data
    s <- simulate_percell(fit, nd, nc, seed = 20261221)
    sf <- fit_percell(s$tpm, s$donor, s$type, cores)
    real <- c(fit, list(detected = colSums(d$tpm[fit$pool, ] >= 1)))
    sim <- c(sf, list(detected = colSums(s$tpm >= 1)))
    r <- cbind(dataset = ds, realism_rows(real, sim))
    print(r); all[[ds]] <- r
    saveRDS(calibrate_loss(fit, 0.2, seed = 1), file.path(out, paste0("loss_", ds, ".rds")))
  }
  utils::write.csv(do.call(rbind, all), file.path(out, "realism.csv"), row.names = FALSE)
}

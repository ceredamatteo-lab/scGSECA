# Simulation: metrics of one case and the run grid (spec 2026-12-13).

# fpr: unaltered sets with p <= 0.05 (nominal). Calls: BH FDR <= 0.05 over all sets.
# direction: among called altered sets, the share whose shift sign matches the set's direction (when shift given).
# Rows written before F1 = 0 was defined for no true calls: power 0 means F1 0.
fill_f1 <- function(r) { r$f1[is.na(r$f1) & !is.na(r$power) & r$power == 0] <- 0; r }

sim_metrics <- function(p, case, shift = NULL) {
  alt <- case$altered; nul <- setdiff(names(case$sets), alt)
  called <- stats::p.adjust(p[names(case$sets)], "BH") <= 0.05
  tp <- sum(called[alt]); fp <- sum(called[nul])
  power <- if (length(alt)) tp / length(alt) else NA_real_
  precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  # F1 = 2TP / (2TP + FP + FN); 0 when nothing true is called, NA only without altered sets
  f1 <- if (length(alt)) 2 * tp / (2 * tp + fp + (length(alt) - tp)) else NA_real_
  direction <- NA_real_
  if (!is.null(shift) && tp > 0) {
    hit <- alt[called[alt]]
    direction <- mean(sign(shift[hit]) == case$direction[hit])
  }
  data.frame(fpr = mean(p[nul] <= 0.05), power = power, precision = precision, f1 = f1, direction = direction,
             n_altered = length(alt), n_sets = length(case$sets))
}

# The 632 cases of one fit (decided 2026-12-13 after the pilot): nulls 200 (10 seeds, main grid + size sweep),
# fold-change 72 (+72 confounded), dispersion 144 (+144 confounded), 3 seeds each, main grid only.
# Seeds are offset per study so no two studies share one.
sim_grid <- function() {
  main <- data.frame(n_donor = 6, n_cell = 30)
  sweep <- expand.grid(n_donor = c(4, 8), n_cell = c(15, 50))
  pbg <- expand.grid(P = c(25, 100), beta = c(0.05, 0.25), gamma = c(0.25, 0.5))
  mk <- function(study, base, sizes, seeds, offset) {
    g <- merge(merge(base, sizes), data.frame(seed = offset + seeds))
    cbind(study = study, g, stringsAsFactors = FALSE)
  }
  one <- data.frame(fc = 1, Ds = 1, fcd = 1)
  nul <- merge(data.frame(P = c(25, 100), beta = 0, gamma = 0), one)
  fcg <- merge(pbg, data.frame(fc = c(1.5, 2, 3), Ds = 1, fcd = 1))
  dsg <- merge(pbg, merge(data.frame(fc = 1, Ds = c(1.5, 3, 10)), data.frame(fcd = c(1, 1.25))))
  g <- rbind(mk("null", nul, rbind(main, sweep), 1:10, 1000), mk("sparsity_null", nul, rbind(main, sweep), 1:10, 2000),
             mk("fc", fcg, main, 1:3, 3000), mk("fc_confounded", fcg, main, 1:3, 5000),
             mk("dispersion", dsg, main, 1:3, 4000), mk("dispersion_confounded", dsg, main, 1:3, 6000))
  g[, c("study", "P", "beta", "gamma", "fc", "Ds", "fcd", "n_donor", "n_cell", "seed")]
}

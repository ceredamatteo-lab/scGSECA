# Simulation: metrics of one case and the run grid (spec 2026-12-13).

# fpr: unaltered sets with p <= 0.05 (nominal). Calls: BH FDR <= 0.05 over all sets.
# direction: among called altered sets, the share whose shift sign matches the set's direction (when shift given).
sim_metrics <- function(p, case, shift = NULL) {
  alt <- case$altered; nul <- setdiff(names(case$sets), alt)
  called <- stats::p.adjust(p[names(case$sets)], "BH") <= 0.05
  tp <- sum(called[alt]); fp <- sum(called[nul])
  power <- if (length(alt)) tp / length(alt) else NA_real_
  precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  f1 <- if (is.na(power) || is.na(precision)) NA_real_ else if (power + precision == 0) 0 else 2 * power * precision / (power + precision)
  direction <- NA_real_
  if (!is.null(shift) && tp > 0) {
    hit <- alt[called[alt]]
    direction <- mean(sign(shift[hit]) == case$direction[hit])
  }
  data.frame(fpr = mean(p[nul] <= 0.05), power = power, precision = precision, f1 = f1, direction = direction,
             n_altered = length(alt), n_sets = length(case$sets))
}

# The 1,080 cases of one fit: nulls 200, fold-change 120 (+120 confounded), size sweep 160,
# dispersion 240 (+240 confounded). Seeds are offset per study so no two studies share one.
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
             mk("fc", fcg, main, 1:5, 3000), mk("fc_confounded", fcg, main, 1:5, 5000),
             mk("fc", merge(pbg, data.frame(fc = 2, Ds = 1, fcd = 1)), sweep, 1:5, 7000),
             mk("dispersion", dsg, main, 1:5, 4000), mk("dispersion_confounded", dsg, main, 1:5, 6000))
  g[, c("study", "P", "beta", "gamma", "fc", "Ds", "fcd", "n_donor", "n_cell", "seed")]
}

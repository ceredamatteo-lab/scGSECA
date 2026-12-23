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

# Per-cell study (spec 2026-12-20): 192 cases per dataset. Nulls 120 (null, loss_null; 10 seeds; P 25 and 100
# in the main size, P 25 in the size sweep); switch and switch_loss 72 (P x beta x gamma x 3 seeds).
percell_grid <- function() {
  main <- data.frame(n_donor = 6, n_cell = 30)
  sweep <- expand.grid(n_donor = c(4, 8), n_cell = c(15, 50))
  mk <- function(study, base, seeds, offset) cbind(study = study, merge(base, data.frame(seed = offset + seeds)),
                                                     stringsAsFactors = FALSE)
  nul <- rbind(merge(data.frame(P = c(25, 100), beta = 0, gamma = 0), main),
               merge(data.frame(P = 25, beta = 0, gamma = 0), sweep))
  sw <- merge(expand.grid(P = c(25, 100), beta = c(0.05, 0.25), gamma = c(0.1, 0.25, 0.5)), main)
  g <- rbind(mk("null", nul, 1:10, 7000), mk("loss_null", nul, 1:10, 8000),
             mk("switch", sw, 1:3, 9000), mk("switch_loss", sw, 1:3, 10000))
  g[, c("study", "P", "beta", "gamma", "n_donor", "n_cell", "seed")]
}

# The pre-stated verdict over realism-passing datasets: calibration (scGSECA mean type I error <= 0.075 in
# every null and loss-null grid cell) and a power advantage (switch study, mean power minus
# max(UCell, AUCell) >= 0.10 in every passing dataset, with at least two passing).
percell_verdict <- function(r, realism_pass) {
  ok <- names(realism_pass)[realism_pass]
  if (!length(ok)) return(list(calibrated = FALSE, calibration = NULL, margins = numeric(0), advantage = FALSE, datasets = ok))
  r <- r[r$dataset %in% ok, ]
  nul <- r[r$study %in% c("null", "loss_null") & r$method == "scgseca", ]
  cal <- stats::aggregate(fpr ~ dataset + study + P + n_donor + n_cell, nul, mean)
  sw <- r[r$study == "switch", ]
  pw <- stats::aggregate(power ~ dataset + method, sw, mean)
  margin <- vapply(ok, function(d) {
    x <- pw[pw$dataset == d, ]; m <- setNames(x$power, x$method)
    unname(m["scgseca"] - max(m[c("ucell_set", "aucell_set")]))
  }, numeric(1))
  list(calibrated = nrow(cal) > 0 && all(cal$fpr <= 0.075), calibration = cal, margins = margin,
       advantage = length(ok) >= 2 && all(margin >= 0.10), datasets = ok)
}

# scGSECA minus UCell power, paired by case, per switch study. Cases with the same seed share their cells,
# so the seed is the unit of replication: the SE is taken over seed means.
paired_by_seed <- function(r) {
  keys <- c("P", "beta", "gamma", "seed")
  do.call(rbind, lapply(unique(r$study[startsWith(r$study, "switch")]), function(st) {
    z <- r[r$study == st, ]
    m <- merge(z[z$method == "scgseca", c(keys, "power")], z[z$method == "ucell_set", c(keys, "power")], by = keys)
    d <- m$power.x - m$power.y; b <- tapply(d, m$seed, mean)
    data.frame(study = st, mean = mean(b), se = stats::sd(b) / sqrt(length(b)), seeds = length(b),
               wins = sum(d > 0), ties = sum(d == 0), losses = sum(d < 0))
  }))
}

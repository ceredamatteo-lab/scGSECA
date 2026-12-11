# Benchmark: the go rule from the design (fixed before the confirmation runs).
#
# On every dataset:
#   1. scGSECA calls at most 7.5% of null sets at p <= 0.05, with no effect
#      and with unequal depth (scenarios "null" and "depth");
#   2. its mean power over the three alteration types is no more than 0.10
#      below the better of UCell and AUCell, both run with the same null as
#      scGSECA (ucell_set, aucell_set);
#   3. among altered sets found in "uniform" (genes lowered in X), pooled over
#      all cases, at least 90% have shift < 0 (design 2026-12-11).

ALTERATIONS <- c("uniform", "cells", "both")

# datasets, seeds: what the pre-stated design expects. A missing dataset is an error;
# a dataset with missing seeds or cases is marked incomplete and cannot give go.
decide <- function(results, datasets = NULL, seeds = NULL) {
  if (!is.null(datasets)) {
    miss <- setdiff(datasets, results$dataset)
    if (length(miss)) stop("decide: no results for dataset(s) ", paste(miss, collapse = ", "))
    results <- results[results$dataset %in% datasets, ]
  }
  per_dataset <- lapply(split(results, results$dataset), function(r) {
    n <- table(paste(r$seed, r$method))
    complete <- length(unique(n)) == 1 &&
      (is.null(seeds) || setequal(unique(r$seed), seeds)) &&
      length(unique(table(r$method))) == 1
    m <- function(meth, scen, col) mean(r[r$method == meth & r$scenario %in% scen, col], na.rm = TRUE)
    power <- function(meth) mean(vapply(ALTERATIONS, function(s) m(meth, s, "power"), numeric(1)))
    fpr_null <- m("scgseca", "null", "fpr"); fpr_depth <- m("scgseca", "depth", "fpr")
    p_sc <- power("scgseca"); p_best <- max(power("ucell_set"), power("aucell_set"))
    u <- r[r$method == "scgseca" & r$scenario == "uniform" & !is.na(r$n_found) & r$n_found > 0, ]
    direction <- if (nrow(u)) sum(u$direction * u$n_found) / sum(u$n_found) else NA_real_
    data.frame(dataset = r$dataset[1], fpr_null = fpr_null, fpr_depth = fpr_depth,
               power_scgseca = p_sc, power_best_same_null = p_best,
               power_ucell = power("ucell"), power_aucell = power("aucell"),
               direction = direction,
               complete = complete,
               calibrated = isTRUE(fpr_null <= 0.075 && fpr_depth <= 0.075),
               power_ok = isTRUE(p_sc >= p_best - 0.10 - 1e-12),
               direction_ok = isTRUE(direction >= 0.9))
  })
  table <- do.call(rbind, per_dataset); rownames(table) <- NULL
  list(calibrated = all(table$calibrated), power_ok = all(table$power_ok),
       direction_ok = all(table$direction_ok),
       complete = all(table$complete),
       go = all(table$complete & table$calibrated & table$power_ok & table$direction_ok), table = table)
}

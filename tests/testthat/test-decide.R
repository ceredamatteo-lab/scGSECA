# Hand-made results: every rule met unless a test changes it.
fake <- function(fpr_null = .05, fpr_depth = .05, gap = .05, direction = .95, bad_dataset = NULL) {
  g <- expand.grid(dataset = c("pancreas", "gbm"), seed = 1:3, set_size = c(25, 100),
                   scenario = c("null", "depth", "uniform", "cells", "both"), lfc = c(.25, .5, 1),
                   method = c("scgseca", "ucell_set", "aucell_set", "ucell", "aucell"), stringsAsFactors = FALSE)
  g$fpr <- .05; g$power <- NA_real_; g$direction <- NA_real_; g$n_found <- NA_real_
  alt <- g$scenario %in% c("uniform", "cells", "both")
  g$power[alt] <- .6
  g$power[alt & g$method == "ucell_set"] <- .6 + gap
  g$power[alt & g$method == "aucell_set"] <- .55
  sc <- g$method == "scgseca"
  g$fpr[sc & g$scenario == "null"] <- fpr_null
  g$fpr[sc & g$scenario == "depth"] <- fpr_depth
  g$direction[sc & g$scenario == "uniform"] <- direction
  g$n_found[sc & g$scenario == "uniform"] <- 10
  if (!is.null(bad_dataset)) g$fpr[sc & g$scenario == "null" & g$dataset == bad_dataset] <- .2
  g
}

test_that("all rules met gives go", {
  d <- decide(fake()); expect_true(d$go); expect_true(d$calibrated); expect_true(d$power_ok); expect_true(d$direction_ok)
})
test_that("false positives above 7.5% fail calibration", {
  expect_false(decide(fake(fpr_null = .09))$calibrated)
  expect_false(decide(fake(fpr_depth = .09))$calibrated)
  expect_false(decide(fake(fpr_depth = .09))$go)
})
test_that("power more than 0.10 below the better competitor fails", {
  expect_false(decide(fake(gap = .12))$power_ok)
  expect_true(decide(fake(gap = .08))$power_ok)
})
test_that("classes changing the wrong way fail", {
  expect_false(decide(fake(direction = .85))$direction_ok)
})
test_that("failing on one dataset only is no go", {
  d <- decide(fake(bad_dataset = "gbm")); expect_false(d$go)
  expect_equal(nrow(d$table), 2); expect_true(d$table$calibrated[d$table$dataset == "pancreas"])
})
test_that("direction is pooled over found sets, and no found set is never a pass", {
  g <- fake(); u <- which(g$method == "scgseca" & g$scenario == "uniform")
  alt <- ave(seq_along(u), g$dataset[u], FUN = function(i) seq_along(i) %% 2)   # alternate within each dataset
  g$direction[u] <- ifelse(alt == 1, 1, .9); expect_true(decide(g)$direction_ok)
  g$direction[u] <- ifelse(alt == 1, 1, .82); g$n_found[u] <- ifelse(alt == 1, 1, 19)
  expect_false(decide(g)$direction_ok)   # per-case mean .91 passes, pooled (1 + 15.58) / 20 = .83 fails
  g$direction[u] <- NA; g$n_found[u] <- 0; expect_false(decide(g)$direction_ok)
})

test_that("incomplete results never give go, and missing values are not a pass", {
  g <- fake()
  expect_true(decide(g, datasets = c("pancreas", "gbm"), seeds = 1:3)$go)
  expect_error(decide(g, datasets = c("pancreas", "gbm", "lawlor"), seeds = 1:3), "lawlor")
  d <- decide(g[!(g$dataset == "gbm" & g$seed == 3), ], datasets = c("pancreas", "gbm"), seeds = 1:3)
  expect_false(d$go); expect_false(d$table$complete[d$table$dataset == "gbm"])
  h <- g[!(g$method == "scgseca" & g$scenario == "null" & g$dataset == "gbm"), ]
  expect_false(decide(h)$calibrated); expect_false(decide(h)$go)
})

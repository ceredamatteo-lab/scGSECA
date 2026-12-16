test_that("fit_sim_params recovers NB means and dispersions and stays finite", {
  set.seed(1); g <- 400; n <- 300
  mu <- setNames(exp(runif(g, log(5), log(500))), paste0("g", 1:g))
  phi <- 0.5
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 1 / phi), g, dimnames = list(names(mu), paste0("c", 1:n)))
  y[1, ] <- 7L                                   # zero variance, never zero
  donor <- setNames(rep(c("a", "b", "c"), each = 100), colnames(y))
  p <- fit_sim_params(y, donor, setNames(rep(1000, g), names(mu)))
  expect_true(all(is.finite(p$phi)) && all(p$phi >= 0.01))
  expect_equal(median(p$phi[-1]), phi, tolerance = 0.15)
  expect_true(cor(log(p$mu[-1]), log(mu[names(p$mu)[-1]])) > 0.99)
  expect_true(all(is.finite(p$drop_logit)))
  expect_gte(p$sigma_d, 0.05)
  expect_true(all(p$pool %in% names(p$lengths)))
})
test_that("fit_sim_params separates gene-specific dropout from NB dispersion", {
  set.seed(11); g <- 1500; n <- 300
  mu <- setNames(exp(runif(g, log(2), log(2000))), paste0("g", 1:g))
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 1 / 0.5), g, dimnames = list(names(mu), paste0("c", 1:n)))
  on <- runif(g, 0.2, 1)                                                   # on/off genes, independent of the mean
  y[matrix(runif(g * n), g) > on] <- 0L
  p <- fit_sim_params(y, setNames(rep(c("a", "b"), each = 150), colnames(y)), setNames(round(runif(g, 500, 5000)), names(mu)))
  expect_equal(median(p$phi), 0.5, tolerance = 0.3)
  sim <- simulate_counts(p, 2, 150, seed = 2)$counts
  expect_gt(cor(rowMeans(sim[names(p$mu), ] == 0), rowMeans(y[names(p$mu), ] == 0)), 0.95)
})
test_that("cell capture spread and centre are matched to the real detected-gene median and IQR", {
  set.seed(12); g <- 2000; n <- 200
  mu <- setNames(exp(runif(g, log(2), log(2000))), paste0("g", 1:g))
  eff <- rnorm(n, 0, 1)                                                    # true per-cell x0 offsets
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 2), g, dimnames = list(names(mu), paste0("c", 1:n)))
  pd <- 1 / (1 + exp(1.5 * (outer(log(mu / sum(mu) * 1e6), rep(1, n)) - 4 - rep(eff, each = g))))
  y[matrix(runif(g * n), g) < pd] <- 0L
  p <- fit_sim_params(y, setNames(rep(c("a", "b"), each = 100), colnames(y)), setNames(round(runif(g, 500, 5000)), names(mu)))
  real <- colSums(y > 0)
  sim <- colSums(simulate_counts(p, 2, 100, seed = 3)$counts > 0)
  expect_equal(median(sim) / median(real), 1, tolerance = 0.05)
  expect_equal(IQR(sim) / IQR(real), 1, tolerance = 0.25)
  expect_gt(p$tau, 0)
})

test_that("low-count genes keep their observed detection rate", {
  set.seed(13); g <- 1500; n <- 200
  mu <- setNames(c(runif(500, 0.2, 1.5), exp(runif(1000, log(2), log(500)))), paste0("g", 1:g))
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 2), g, dimnames = list(names(mu), paste0("c", 1:n)))
  p <- fit_sim_params(y, setNames(rep(c("a", "b"), each = 100), colnames(y)), setNames(round(runif(g, 500, 5000)), names(mu)))
  low <- intersect(names(mu)[1:500], names(p$mu))
  sim <- simulate_counts(p, 2, 100, seed = 4)$counts
  expect_lt(abs(mean(rowMeans(sim[low, ] > 0)) - mean(rowMeans(y[low, ] > 0))), 0.05)
})
test_that("highly detected overdispersed genes fit without overflow", {
  set.seed(14); g <- 600; n <- 200
  mu <- setNames(exp(runif(g, log(50), log(5000))), paste0("g", 1:g))
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 1 / 0.05), g, dimnames = list(names(mu), paste0("c", 1:n)))
  y[1:100, ] <- y[1:100, ] * rbinom(100 * n, 1, 0.98) * sample(c(1L, 20L), 100 * n, TRUE, c(0.9, 0.1))   # detected in ~98%, heavy tails
  p <- fit_sim_params(y, setNames(rep(c("a", "b"), each = 100), colnames(y)), setNames(round(runif(g, 500, 5000)), names(mu)))
  real_pm <- max(rowMeans(t(t(y) / colSums(y)) * 1e6))
  expect_true(all(is.finite(p$mu))); expect_lt(max(p$mu), 5 * real_pm)
  sim <- simulate_counts(p, 2, 100, seed = 5)$counts
  expect_false(anyNA(sim))
})
test_that("truncated_nb stays finite and positive for extreme overdispersion", {
  r <- truncated_nb(c(89, 3.3, 0.58, 346), c(2.1e5, 129, 0.087, 2.8e6))
  expect_true(all(is.finite(r$mu) & r$mu > 0 & is.finite(r$phi) & r$phi >= 0.01))
})

p_toy <- local({                                     # Smart-seq-like: NB counts, logistic dropout, cell capture offsets
  set.seed(2); g <- 3000; n <- 120
  mu <- exp(runif(g, 0, 6)); pm <- log(mu / sum(mu) * 1e6)
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 2), g, dimnames = list(paste0("g", 1:g), paste0("c", 1:n)))
  pd <- 1 / (1 + exp(1.5 * (outer(pm, rep(1, n)) - 4 - rep(rnorm(n, 0, 0.5), each = g))))
  y[matrix(runif(g * n), g) < pd] <- 0L
  fit_sim_params(y, setNames(rep(c("a", "b", "c"), 40), colnames(y)), setNames(round(runif(g, 500, 5000)), rownames(y)))
})
test_that("make_sim_case builds within-donor cohorts and disjoint altered sets", {
  cs <- make_sim_case(p_toy, "fc", P = 25, beta = 0.25, gamma = 0.5, fc = 2, n_donor = 4, n_cell = 10, seed = 1, n_sets = 40)
  expect_equal(levels(cs$cohort), c("Y", "X")); expect_true(all(table(cs$donor, cs$cohort) == 10))
  alt <- unlist(lapply(cs$sets[cs$altered], head, round(25 * 0.5))); expect_false(anyDuplicated(alt) > 0)
  expect_equal(length(cs$altered), 10); expect_setequal(unique(cs$direction), c(-1, 1))
  expect_true(all(lengths(cs$sets) == 25))
})
test_that("altered genes are capped at 10% of the pool by lowering the number of sets", {
  cs <- make_sim_case(p_toy, "fc", P = 25, beta = 0.25, gamma = 0.5, fc = 2, n_donor = 2, n_cell = 5, seed = 1, n_sets = 200)
  n <- min(200, floor(0.1 * length(p_toy$pool) / (0.25 * 0.5 * 25)))
  expect_equal(length(cs$sets), n)
  expect_lte(length(cs$altered) * round(0.5 * 25), 0.1 * length(p_toy$pool))
})
test_that("dispersion at fcd 1 keeps the mean and raises the variance", {
  a <- make_sim_case(p_toy, "dispersion", P = 25, beta = 0.25, gamma = 1, Ds = 10, fcd = 1, n_donor = 1, n_cell = 400, seed = 3, n_sets = 8)
  g <- unlist(a$sets[a$altered]); x <- a$cohort == "X"
  r <- a$counts[g, x] / colSums(a$counts[, x]); s <- a$counts[g, !x] / colSums(a$counts[, !x])
  expect_equal(mean(rowMeans(r)) / mean(rowMeans(s)), 1, tolerance = 0.1)
  expect_gt(median(apply(r, 1, var) / apply(s, 1, var), na.rm = TRUE), 2)     # genes never seen in Y give 0/0
})
test_that("the sparsity shift lowers detected genes per X cell by about 20%", {
  sh <- calibrate_drop_shift(p_toy, 0.2, seed = 1)
  cs <- make_sim_case(p_toy, "sparsity_null", P = 25, beta = 0, gamma = 0, drop_shift = sh, n_donor = 2, n_cell = 50, seed = 4, n_sets = 10)
  det <- colSums(cs$counts > 0); x <- cs$cohort == "X"
  expect_equal(1 - median(det[x]) / median(det[!x]), 0.2, tolerance = 0.04)
  expect_length(cs$altered, 0)
})
test_that("simulated cells pass scGSECA's tie check", {
  cs <- make_sim_case(p_toy, "null", P = 25, beta = 0, gamma = 0, n_donor = 2, n_cell = 10, seed = 5, n_sets = 10)
  expect_silent(assign_classes(to_tpm(cs$counts, p_toy$lengths)))
})
test_that("the same seed gives the same case", {
  a <- make_sim_case(p_toy, "fc", P = 25, beta = 0.05, gamma = 0.5, fc = 2, n_donor = 2, n_cell = 5, seed = 9, n_sets = 20)
  b <- make_sim_case(p_toy, "fc", P = 25, beta = 0.05, gamma = 0.5, fc = 2, n_donor = 2, n_cell = 5, seed = 9, n_sets = 20)
  expect_identical(a, b)
})

test_that("sim_metrics counts calls correctly", {
  cs <- list(sets = setNames(vector("list", 10), sprintf("set%04d", 1:10)), altered = sprintf("set%04d", 1:4),
             direction = setNames(c(1, 1, -1, -1), sprintf("set%04d", 1:4)))
  p <- setNames(c(1e-4, 1e-4, 1e-4, 0.9, 0.01, rep(0.5, 5)), names(cs$sets))
  m <- sim_metrics(p, cs, shift = setNames(c(.3, -.2, -.4, .1, rep(0, 6)), names(cs$sets)))
  expect_equal(m$fpr, 1 / 6); expect_equal(m$power, 3 / 4); expect_equal(m$precision, 3 / 4)
  expect_equal(m$f1, 3 / 4); expect_equal(m$direction, 2 / 3); expect_equal(m$n_sets, 10)
})
test_that("sim_metrics on a null case gives NA power and no direction", {
  cs <- list(sets = setNames(vector("list", 5), sprintf("set%04d", 1:5)), altered = character(0), direction = numeric(0))
  m <- sim_metrics(setNames(c(0.01, 0.2, 0.3, 0.6, 0.9), names(cs$sets)), cs)
  expect_equal(m$fpr, 0.2); expect_true(is.na(m$power)); expect_true(is.na(m$direction))
})
test_that("sim_grid has the 632 cases per fit decided on 2026-12-13", {
  g <- sim_grid(); expect_equal(nrow(g), 632)
  expect_equal(sum(g$study %in% c("null", "sparsity_null")), 200)
  expect_equal(sum(!g$study %in% c("null", "sparsity_null") & g$n_donor != 6), 0)
  expect_equal(max(g$seed[g$study == "dispersion"]), 4003)
  expect_false(anyDuplicated(g[, c("study", "P", "beta", "gamma", "fc", "Ds", "fcd", "n_donor", "n_cell", "seed")]) > 0)
})
test_that("run_simulation.R appends one row per method and does not repeat on resume", {
  d <- file.path(tempdir(), "simrun"); dir.create(d, showWarnings = FALSE)
  saveRDS(p_toy, file.path(d, "toy.rds")); out <- file.path(d, "res.csv"); unlink(out)
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
  run <- function() system2(file.path(R.home("bin"), "Rscript"),
    c(file.path(root, "Scripts/simulation/run_simulation.R"), "--params", d, "--dataset", "toy", "--out", out,
      "--rows", "1:1", "--n-sets", "20", "--cores", "1"), stdout = TRUE, stderr = TRUE)
  old <- setwd(root); on.exit(setwd(old))
  run(); run()
  r <- read.csv(out)
  expect_equal(nrow(r), 4); expect_setequal(r$method, c("scgseca", "ucell_set", "aucell_set", "fry_mixed"))
  expect_true(all(r$study == "null"))
})

test_that("sim_metrics gives F1 = 0, not NA, when a method calls nothing", {
  sets <- list(a = "g1", b = "g2", c = "g3")
  case <- list(sets = sets, altered = "a", direction = c(a = 1))
  m <- sim_metrics(c(a = 0.9, b = 0.9, c = 0.9), case)
  expect_equal(m$power, 0)
  expect_equal(m$f1, 0)
})

test_that("fill_f1 restores F1 = 0 on stored rows with power 0 and no calls", {
  r <- data.frame(power = c(0, 0.5, NA), f1 = c(NA, NA, NA))
  expect_equal(fill_f1(r)$f1, c(0, NA, NA))
})

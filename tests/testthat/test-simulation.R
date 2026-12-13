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
  expect_true(all(is.finite(drop_prob(p$mu, p$drop))))
  expect_gte(p$sigma_d, 0.05)
  expect_true(all(p$pool %in% names(p$lengths)))
})
test_that("drop_prob falls with mean", {
  expect_true(drop_prob(1, c(k = 2, x0 = 1)) > drop_prob(100, c(k = 2, x0 = 1)))
})

p_toy <- local({
  set.seed(2); g <- 3000
  y <- matrix(rnbinom(g * 120, mu = rep(exp(runif(g, 0, 6)), 120), size = 2), g,
              dimnames = list(paste0("g", 1:g), paste0("c", 1:120)))
  fit_sim_params(y, setNames(rep(c("a", "b", "c"), 40), colnames(y)), setNames(round(runif(g, 500, 5000)), rownames(y)))
})
test_that("make_sim_case builds within-donor cohorts and disjoint altered sets", {
  cs <- make_sim_case(p_toy, "fc", P = 25, beta = 0.25, gamma = 0.5, fc = 2, n_donor = 4, n_cell = 10, seed = 1, n_sets = 40)
  expect_equal(levels(cs$cohort), c("Y", "X")); expect_true(all(table(cs$donor, cs$cohort) == 10))
  alt <- unlist(lapply(cs$sets[cs$altered], head, round(25 * 0.5))); expect_false(anyDuplicated(alt) > 0)
  expect_equal(length(cs$altered), 10); expect_setequal(unique(cs$direction), c(-1, 1))
  expect_true(all(lengths(cs$sets) == 25))
})
test_that("too small a pool lowers the number of sets by the spec rule", {
  cs <- make_sim_case(p_toy, "fc", P = 100, beta = 0.25, gamma = 0.5, fc = 2, n_donor = 2, n_cell = 5, seed = 1)
  expect_equal(length(cs$sets), min(1000, floor(length(p_toy$pool) / (2 * 0.25 * 0.5 * 100))))
})
test_that("dispersion at fcd 1 keeps the mean and raises the variance", {
  a <- make_sim_case(p_toy, "dispersion", P = 25, beta = 0.25, gamma = 1, Ds = 10, fcd = 1, n_donor = 1, n_cell = 400, seed = 3, n_sets = 8)
  g <- unlist(a$sets[a$altered]); x <- a$cohort == "X"
  r <- a$counts[g, x] / colSums(a$counts[, x]); s <- a$counts[g, !x] / colSums(a$counts[, !x])
  expect_equal(mean(rowMeans(r)) / mean(rowMeans(s)), 1, tolerance = 0.1)
  expect_gt(median(apply(r, 1, var) / apply(s, 1, var)), 2)
})
test_that("the sparsity shift lowers detected genes per X cell by about 20%", {
  sh <- calibrate_x0_shift(p_toy, 0.2, seed = 1)
  cs <- make_sim_case(p_toy, "sparsity_null", P = 25, beta = 0, gamma = 0, x0_shift = sh, n_donor = 2, n_cell = 50, seed = 4, n_sets = 10)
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

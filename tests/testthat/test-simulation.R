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

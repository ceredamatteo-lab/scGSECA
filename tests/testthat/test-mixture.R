two <- function(seed = 1) { set.seed(seed); pmax(c(rnorm(3000, 2, .5), rnorm(2000, 7, 1)), 0.01) }   # all TPM >= 1

test_that("em2 recovers two well-separated components", {
  f <- em2(two())
  expect_lt(max(abs(f$mu - c(2, 7))), 0.1)
  expect_lt(abs(f$lambda[1] - 0.6), 0.03)
  expect_equal(dim(f$post), c(5000L, 2L))
})

test_that("bic1 uses the 2 log n penalty", {
  x <- two(); n <- length(x); s <- sqrt(mean((x - mean(x))^2))
  expect_equal(bic1(x), 2 * log(n) - 2 * sum(dnorm(x, mean(x), s, log = TRUE)))
  f <- em2(x); expect_equal(bic2(f, n), 5 * log(n) - 2 * f$loglik)
})

test_that("cell_call says unimodal for one Gaussian and bimodal for two", {
  set.seed(2); expect_false(cell_call(rnorm(5000, 3, 1.5))$bimodal)
  expect_true(cell_call(two())$bimodal)
})

test_that("cell_call is deterministic for a fixed seed", {
  set.seed(3); x <- c(rnorm(800, 1, 1), rnorm(400, 4, 1.2))
  expect_identical(cell_call(x, seed = 5), cell_call(x, seed = 5))
})

test_that("classes follow the legacy rule", {
  x <- two(); v <- setNames(c(2^x, rep(0.5, 100)), paste0("g", seq_len(length(x) + 100)))
  k <- classes_mixture_cell(v, ref_mu1 = 1)
  expect_true(all(k[5001:5100] == 0L))
  f <- em2(x, cell_call(x)$mu)
  le <- f$post[, 1] >= 0.8 | x < f$mu[1]
  he <- (f$post[, 2] >= 0.8 | x > f$mu[2]) & !(x < f$mu[1])
  expect_true(all(k[1:5000][le] == 1L))
  expect_true(all(k[1:5000][he] %in% 3:6))
  expect_true(all(k[1:5000][!le & !he] == 2L))
  q <- quantile(x[he], c(.25, .5, .75))
  expect_true(all(k[1:5000][he & x <= q[1]] == 3L))
  expect_true(all(k[1:5000][he & x > q[3]] == 6L))
  expect_identical(names(k), names(v))
})

test_that("a unimodal cell is LE below ref_mu1 and ME otherwise", {
  set.seed(4); v <- setNames(2^rnorm(3000, 3, 1.5), paste0("g", 1:3000)); v <- pmax(v, 1)
  expect_true(all(classes_mixture_cell(v, ref_mu1 = 5) == 1L))
  expect_true(all(classes_mixture_cell(v, ref_mu1 = 1) == 2L))
})

test_that("few expressed genes or ties do not fail", {
  set.seed(5)
  v1 <- setNames(c(2^rnorm(30, 3), rep(0, 970)), paste0("g", 1:1000))
  k1 <- classes_mixture_cell(v1, ref_mu1 = 2)
  expect_true(all(k1[1:30] %in% 1:2)); expect_true(all(k1[31:1000] == 0L))
  v2 <- setNames(rep(c(2, 4, 8, 16), 250), paste0("g", 1:1000))
  expect_length(classes_mixture_cell(v2, ref_mu1 = 2), 1000)
  expect_false(fit_cell(v1)$bimodal)
})

test_that("classes_mixture keeps dimnames and fit_cell reports parameters", {
  x <- two(); m <- cbind(a = 2^x, b = 2^rev(x)); rownames(m) <- paste0("g", 1:5000)
  k <- classes_mixture(m, ref_mu1 = 1)
  expect_identical(dimnames(k), dimnames(m)); expect_true(is.integer(k))
  p <- fit_cell(m[, "a"])
  expect_true(p$bimodal); expect_lt(abs(p$mu2 - 7), 0.15); expect_equal(p$nu, 0)
})

test_that("best_em2 keeps the highest log-likelihood over the vote start and the fixed starts", {
  set.seed(7); x <- c(rnorm(1500, 1, .4), rnorm(900, 3, .5), rnorm(1200, 6.5, .8))   # three humps: several optima
  b <- best_em2(x, c(1, 3))
  lls <- vapply(c(list(c(1, 3)), lapply(STARTS, function(s) quantile(x, s, names = FALSE))), function(m) em2(x, m)$loglik, 1)
  expect_equal(b$loglik, max(lls))
  expect_gte(b$loglik, em2(x, c(1, 3))$loglik)
})

test_that("mixture_cell gives the classes, parameters and posteriors of one fit", {
  x <- two(); v <- setNames(c(2^x, rep(0.5, 100)), paste0("g", seq_len(length(x) + 100)))
  m <- mixture_cell(v)
  expect_identical(classes_from_fit(m, v, ref_mu1 = 1), classes_mixture_cell(v, ref_mu1 = 1))
  expect_equal(m$par, fit_cell(v))
  expect_true(all(is.na(m$p_he[5001:5100])))
  expect_true(all(m$p_he[1:5000] >= 0 & m$p_he[1:5000] <= 1))
  expect_lt(abs(mean(m$p_he[1:5000]) - 0.4), 0.02)          # the high component's weight
})

test_that("detrunc gives parameters whose normal truncated at 0 has the fitted mean and sd", {
  for (p in list(c(1.5, 0.9), c(2.7, 1.4), c(0.8, 0.7))) {
    d <- detrunc(p[1], p[2])
    a <- (0 - d[1]) / d[2]; z <- 1 - pnorm(a); lam <- dnorm(a) / z
    m <- d[1] + d[2] * lam; s <- d[2] * sqrt(1 + a * lam - lam^2)
    expect_equal(c(m, s), p, tolerance = 1e-4)
  }
  expect_equal(detrunc(7, 1), c(7, 1), tolerance = 1e-6)    # far from 0: no change
})

toy_fit <- function(ng = 400) {
  g <- paste0("g", 1:ng); set.seed(11)
  cells <- data.frame(cell = paste0("r", 1:12), donor = rep(c("dA", "dB", "dC"), each = 4),
                      type = c("A", "A", "B", "B", "A", "A", "B", "B", "A", "A", "A", "A"),
                      nu = .3, bimodal = c(rep(TRUE, 11), FALSE), mu1 = 2.5, s1 = .6, mu2 = 7, s2 = 1, lambda = .6,
                      mu = 4.5, s = 2.2)
  q <- rbind(A = runif(ng, .05, .95), B = runif(ng, .05, .95)); n <- rbind(A = runif(ng, .1, .5), B = runif(ng, .1, .5))
  dimnames(q) <- dimnames(n) <- list(c("A", "B"), g)
  list(cells = cells, q = q, n = n, pool = g, ref_mu1 = 2.5)
}

test_that("null cohorts have equal type composition per donor", {
  s <- simulate_percell(toy_fit(), n_donor = 3, n_cell = 20, seed = 1)
  for (d in unique(s$donor)) {
    i <- s$donor == d
    expect_identical(unname(sort(s$type[i & s$cohort == "Y"])), unname(sort(s$type[i & s$cohort == "X"])))
  }
  expect_identical(names(s$cohort), colnames(s$tpm)); expect_true(all(s$tpm == 0 | s$tpm >= 1))
})

test_that("switch-on raises altered genes in X only, the same genes in every X cell", {
  f <- toy_fit(); on <- paste0("g", 1:20)
  s0 <- simulate_percell(f, 3, 30, seed = 2)
  s1 <- simulate_percell(f, 3, 30, switch = list(genes = on, dir = setNames(rep(1, 20), on)), seed = 2)
  x <- s1$cohort == "X"
  expect_true(all(s1$tpm[on, x] >= 1))                       # every switched gene expressed in every X cell
  expect_gt(mean(log2(s1$tpm[on, x])), 6.5)                    # at the high component's level (mu2 = 7)
  expect_gt(mean(log2(s1$tpm[on, x])) - mean(log2(pmax(s1$tpm[on, !x], 1))), 2)
  expect_equal(s1$tpm[, !x], s0$tpm[, !x])           # Y cells untouched
  expect_equal(s1$tpm[setdiff(f$pool, on), x], s0$tpm[setdiff(f$pool, on), x])
})

test_that("switch-off leaves NE genes NE", {
  f <- toy_fit(); off <- paste0("g", 1:20)
  s0 <- simulate_percell(f, 3, 30, seed = 3)
  s1 <- simulate_percell(f, 3, 30, switch = list(genes = off, dir = setNames(rep(-1, 20), off)), seed = 3)
  x <- s1$cohort == "X"
  expect_true(all(s1$tpm[off, x][s0$tpm[off, x] == 0] == 0))
  expect_true(all(s1$tpm[off, x] < 2^5.5))
})

test_that("a switching subset of zero genes is an error", {
  expect_error(make_percell_case(toy_fit(), "switch", P = 25, beta = .05, gamma = .01, seed = 1, n_sets = 40), "switch")
})

test_that("more simulated donors than real ones cycle over real donors", {
  s <- simulate_percell(toy_fit(), n_donor = 5, n_cell = 4, seed = 4)
  expect_identical(attr(s, "tied")[c("d1", "d4")], c(d1 = "dA", d4 = "dA"))
  expect_identical(unname(attr(s, "tied")["d5"]), "dB")
})

test_that("a tied donor without a type moves that share to its other types", {
  s <- simulate_percell(toy_fit(), n_donor = 3, n_cell = 30, seed = 5)
  expect_true(all(s$type[s$donor == "d3"] == "A"))     # real donor dC has type A only
})

test_that("calibrate_loss gives a 20% drop of median detected genes in X", {
  f <- toy_fit(); sh <- calibrate_loss(f, target = .2, seed = 1)
  s <- simulate_percell(f, 4, 50, loss_shift = sh, seed = 9)
  det <- colSums(s$tpm > 0); x <- s$cohort == "X"
  expect_lt(abs(1 - median(det[x]) / median(det[!x]) - .2), .02)
})

test_that("make_percell_case caps altered genes at 10% of the pool and records n_sets", {
  cs <- make_percell_case(toy_fit(), "switch", P = 25, beta = .25, gamma = .5, seed = 1, n_sets = 1000)
  n_alt_genes <- length(cs$altered) * round(.5 * 25)
  expect_lte(n_alt_genes, .1 * 400); expect_equal(cs$n_sets, length(cs$sets))
  expect_setequal(unique(cs$direction), c(-1, 1))
  expect_identical(names(cs$direction), cs$altered)
})

test_that("simulated components have the fitted (truncated) mean and sd", {
  f <- toy_fit(2000); f$q[] <- 1e-3                                   # every expressed gene in the low component
  f$cells$mu1 <- 0.8; f$cells$s1 <- 0.7; f$cells$bimodal <- TRUE; f$cells$nu <- .05; f$n[] <- .05
  s <- simulate_percell(f, 2, 10, seed = 1)
  x <- log2(s$tpm[s$tpm > 0])
  expect_lt(abs(mean(x) - 0.8), 0.03); expect_lt(abs(sd(x) - 0.7), 0.03)
})

test_that("gen_params gives generating parameters whose EM refit returns the fitted ones", {
  par <- list(bimodal = TRUE, mu1 = 1.519, s1 = 0.914, mu2 = 5.236, s2 = 2.245, lambda = 0.301)
  g <- gen_params(par, n = 6000, seed = 3)
  ref <- t(sapply(1:10, function(i) {
    set.seed(100 + i); hi <- runif(6000) > par$lambda
    x <- ifelse(hi, rtnorm(6000, g$g_mu2, g$g_s2, 0), rtnorm(6000, g$g_mu1, g$g_s1, 0))
    f <- best_em2(x, c(par$mu1, par$mu2)); c(f$mu[1], f$sigma[1], f$mu[2], f$sigma[2])
  }))
  expect_equal(unname(apply(ref, 2, median)), c(1.519, 0.914, 5.236, 2.245), tolerance = 0.03)
})

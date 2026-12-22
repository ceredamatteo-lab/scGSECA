toy_percell <- function(seed = 1, ng = 200, nc = 60) {
  set.seed(seed)
  type <- setNames(rep(c("A", "B"), each = nc / 2), paste0("c", 1:nc))
  donor <- setNames(rep(c("d1", "d2"), nc / 2), names(type))
  hi <- cbind(A = runif(ng) < .4, B = runif(ng) < .4)
  tpm <- sapply(names(type), function(cl) {
    h <- hi[, type[[cl]]]
    v <- ifelse(h, 2^rnorm(ng, 7, 1), 2^rnorm(ng, 2.5, .6))
    v[runif(ng) < .2] <- 0; v
  })
  rownames(tpm) <- paste0("g", 1:ng)
  tpm[1:5, ] <- 0; tpm[1:5, 1:3] <- 50     # five genes detected in 3 of 60 cells (< 10 %)
  list(tpm = tpm, donor = donor, type = type)
}

test_that("fit_percell returns one row per cell with names matched", {
  d <- toy_percell(); f <- fit_percell(d$tpm, d$donor, d$type)
  expect_identical(f$cells$cell, colnames(d$tpm))
  expect_identical(f$cells$type, unname(d$type[colnames(d$tpm)]))
  expect_identical(f$cells$donor, unname(d$donor[colnames(d$tpm)]))
  expect_true(all(c("nu", "bimodal", "mu1", "s1", "mu2", "s2", "lambda", "mu", "s") %in% names(f$cells)))
})

test_that("q and n are in (0, 1)", {
  d <- toy_percell(); f <- fit_percell(d$tpm, d$donor, d$type)
  expect_true(all(f$q > 0 & f$q < 1)); expect_true(all(f$n > 0 & f$n < 1))
  expect_identical(rownames(f$q), c("A", "B")); expect_identical(colnames(f$q), f$pool)
})

test_that("pool keeps genes detected in >= 10% of cells", {
  d <- toy_percell(); f <- fit_percell(d$tpm, d$donor, d$type)
  expect_false(any(paste0("g", 1:5) %in% f$pool))
  expect_true(all(f$pool %in% rownames(d$tpm)[rowMeans(d$tpm >= 1) >= 0.1]))
  expect_true(is.finite(f$ref_mu1))
})

test_that("q is the mean posterior of the high component among expressing bimodal cells", {
  d <- toy_percell(); f <- fit_percell(d$tpm, d$donor, d$type)
  b <- f$cells$cell[f$cells$type == "A" & f$cells$bimodal]; g <- f$pool[1]
  ph <- vapply(b, function(cl) mixture_cell(d$tpm[f$pool, cl])$p_he[[g]], 1)
  expect_equal(f$q["A", g], (sum(ph, na.rm = TRUE) + 0.5) / (sum(!is.na(ph)) + 1))
})

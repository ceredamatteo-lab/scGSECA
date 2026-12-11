cell <- function(n0 = 500) c(2^c(rnorm(900, -1, 1), rnorm(1100, 5, 1.5)), rep(0, n0))
mat <- function(k, f = cell) {
  m <- replicate(k, f())
  dimnames(m) <- list(paste0("g", seq_len(nrow(m))), paste0("c", 1:k))
  m
}

test_that("classes follow expression and zeros stay out", {
  set.seed(1); m <- mat(3); k <- assign_classes(m)
  expect_equal(dimnames(k), dimnames(m))
  expect_true(all(k[m == 0] == 0)); expect_true(all(k[m > 0] > 0))
  expect_true(all(diff(tapply(m[, 1], k[, 1], median)) > 0))
})

test_that("fixed quantile bands: 16% per class up to the 80th percentile, then 20%", {
  x <- c(seq_len(1000), rep(0, 200)); k <- classes_for_cell(x)
  expect_equal(as.numeric(table(k[k > 0])) / 1000, c(.16, .16, .16, .16, .16, .20), tolerance = .001)
  expect_equal(CLASS_BREAKS, c(0, .16, .32, .48, .64, .80, 1))
})

test_that("degenerate cells get classes without error and every cell is kept", {
  expect_equal(classes_for_cell(c(0, 5, 0)), c(0L, 4L, 0L))
  expect_true(all(classes_for_cell(rep(3, 10)) == classes_for_cell(rep(3, 10))[1]))
  set.seed(5); m <- mat(4); expect_equal(ncol(assign_classes(m)), 4)
})

test_that("a cell gets the same classes alone or with others", {
  set.seed(2); m <- mat(3)
  expect_equal(assign_classes(m)[, "c2"], assign_classes(m[, "c2", drop = FALSE])[, 1])
})

test_that("cells without zeros are accepted", {
  set.seed(3); expect_equal(ncol(assign_classes(mat(2, function() cell(0)))), 2)
})

test_that("tied counts stop with an explanation", {
  set.seed(4)
  m <- mat(5, function() rnbinom(3000, mu = exp(c(rnorm(1500, -1), rnorm(1500, 2.5))), size = 2))
  expect_error(assign_classes(m), "same value")
})

x <- rbind(c(4000, 600, 1400, 1350, 1350, 1300), c(0, 5, 5, 5, 5, 5))
y <- rbind(c(3700, 650, 1450, 1400, 1400, 1400), c(0, 5, 5, 5, 5, 5))

test_that("reference values", {
  expect_equal(association_score(x, y), c(-9.53037277, 0), tolerance = 1e-6)
  expect_equal(association_score(x, y), association_score(y, x))
})

test_that("very strong differences stay finite and ordered", {
  a <- association_score(matrix(c(40000, 1e4, 1e4, 1e4, 1e4, 2e4), 1),
                         matrix(c(30000, 12000, 12000, 12000, 12000, 22000), 1))
  expect_equal(a, -1557.308336, tolerance = 1e-6)
})

test_that("counts are gene-cell pairs", {
  k <- matrix(c(1, 1, 6, 0, 6, 6), 3, dimnames = list(c("a", "b", "c"), c("c1", "c2")))
  n <- set_class_counts(k, list(s = c("a", "b"), t = c("c", "zz")))
  expect_equal(n[[1]]["s", ], c(c1 = 2, c2 = 0))
  expect_equal(n[[6]]["s", ], c(c1 = 0, c2 = 1))
  expect_equal(n[[6]]["t", ], c(c1 = 1, c2 = 1))
})

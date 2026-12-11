res <- function() {
  t <- toy(1, shift = 3)
  suppressWarnings(scgseca(toy_classes(t$tpm), t$cohort, t$sets, t$donor, n_perm = 1000))
}
r <- res()

test_that("rows are the passing sets ordered by logAS, columns the six classes", {
  r2 <- r; r2$fdr[1:3] <- 0.01; r2$logAS[1:3] <- c(-5, -50, -20)
  h <- sc_ecmap(r2, fdr = 0.05)
  expect_s4_class(h, "Heatmap")
  pass <- r2[r2$fdr <= 0.05, ]
  expect_equal(rownames(h@matrix), pass$set[order(pass$logAS)])
  expect_equal(colnames(h@matrix), CLASS_NAMES)
})

test_that("top is respected and nothing passing gives NULL with a message", {
  r2 <- r; r2$fdr <- 0.01
  expect_equal(nrow(sc_ecmap(r2, top = 5)@matrix), 5)
  r2$fdr <- 1
  expect_message(h <- sc_ecmap(r2), "no gene set"); expect_null(h)
})

test_that("a PDF is written when file is given", {
  f <- tempfile(fileext = ".pdf"); r2 <- r; r2$fdr[1:4] <- 0.01
  sc_ecmap(r2, file = f)
  expect_true(file.exists(f)); expect_gt(file.size(f), 1000)
})

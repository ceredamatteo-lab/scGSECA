test_that("keep_types drops types under min_type and keeps names aligned", {
  cells <- paste0("c", 1:70)
  d <- list(tpm = matrix(1, 3, 70, dimnames = list(paste0("g", 1:3), cells)),
            donor = setNames(rep(c("a", "b"), 35), cells),
            type = setNames(c(rep("alpha", 40), rep("beta", 30)[1:30]), cells))
  d$type[61:70] <- "delta"                     # alpha 40, beta 20, delta 10
  k <- keep_types(d, min_type = 30)
  expect_setequal(unique(k$type), "alpha")
  expect_identical(names(k$donor), colnames(k$tpm))
  expect_identical(names(k$type), colnames(k$tpm))
})

test_that("keep_types drops labels that are not cell types", {
  cells <- paste0("c", 1:80)
  d <- list(tpm = matrix(1, 2, 80, dimnames = list(c("g1", "g2"), cells)), donor = setNames(rep("a", 80), cells),
            type = setNames(rep(c("alpha", "unsure"), each = 40), cells))
  expect_setequal(unique(keep_types(d)$type), "alpha")
})

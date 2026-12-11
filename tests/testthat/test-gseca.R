run <- function(t, ...) scgseca(toy_classes(t$tpm), t$cohort, t$sets, t$donor, n_perm = 400, ...)

test_that("null sets are controlled, also with unequal depth", {
  f <- function(d) mean(unlist(lapply(1:5, function(s) suppressWarnings(run(toy(s, depth = d)))$p <= .05)))
  expect_lt(f(1), .08); expect_lt(f(.5), .08)
})

test_that("a raised set is found with the right direction", {
  t <- toy(1, shift = 3)
  r <- scgseca(toy_classes(t$tpm), t$cohort, t$sets, t$donor); i <- r$set == "s1"
  expect_lt(r$fdr[i], .05); expect_gt(r$delta_HE4[i], 0); expect_lt(r$delta_LE[i], 0); expect_equal(r$agree_HE4[i], 4)
})

test_that("input order is irrelevant", {
  t <- toy(2); k <- toy_classes(t$tpm)
  a <- suppressWarnings(scgseca(k, t$cohort, t$sets, t$donor, n_perm = 100))
  expect_equal(suppressWarnings(scgseca(k[, sample(ncol(k))], sample(t$cohort), t$sets, rev(t$donor), n_perm = 100)), a)
})

test_that("donors in one cohort only are excluded or refused", {
  t <- toy(3); k <- toy_classes(t$tpm); g <- t$cohort; g[t$donor == "d1"] <- "X"
  expect_message(r <- suppressWarnings(scgseca(k, g, t$sets, t$donor, n_perm = 100)), "d1"); expect_equal(unique(r$n_donors), 3)
  g[] <- ifelse(t$donor %in% c("d1", "d2"), "X", "Y"); expect_error(scgseca(k, g, t$sets, t$donor), "same donors in both cohorts")
})

test_that("bad input is named", {
  t <- toy(4); k <- toy_classes(t$tpm)
  expect_error(scgseca(k, t$cohort[-1], t$sets, t$donor), "c1")
  expect_error(scgseca(k, t$cohort, list(s = paste0("ENSG", 1:20)), t$donor), "no gene set overlaps")
  expect_warning(scgseca(k, t$cohort, t$sets, t$donor, n_perm = 100), "n_perm")
  expect_equal(attr(scgseca(k, t$cohort, t$sets, n_perm = 1000), "scope"), "single sample")
})

test_that("matched random sets have the right bin counts and no repeated gene", {
  by_bin <- list(`1` = 1:5, `2` = 6:105, `3` = 106:2000)
  need <- c(`1` = 5, `2` = 3, `3` = 40)
  idx <- draw_matched(by_bin, need, 500)
  expect_equal(dim(idx), c(500, 48))
  expect_true(all(apply(idx, 1, function(r) !anyDuplicated(r))))
  expect_true(all(rowSums(idx <= 5) == 5)); expect_true(all(rowSums(idx > 5 & idx <= 105) == 3))
  expect_gt(length(unique(as.vector(idx[, 6:8]))), 90)
})

test_that("label permutations are drawn in chunks with the same result", {
  t <- toy(5); k <- toy_classes(t$tpm)
  a <- suppressWarnings(scgseca(k, t$cohort, t$sets, t$donor, n_perm = 60, chunk = 7))
  b <- suppressWarnings(scgseca(k, t$cohort, t$sets, t$donor, n_perm = 60, chunk = 1000))
  expect_equal(a, b)
})

test_that("unnamed gene sets are refused with a message", {
  t <- toy(5); k <- toy_classes(t$tpm)
  expect_error(scgseca(k, t$cohort, unname(t$sets), t$donor), "named list")
})

test_that("missing cohort labels or donors are refused by name", {
  t <- toy(6); k <- toy_classes(t$tpm)
  g <- t$cohort; g[colnames(k)[3]] <- NA
  expect_error(scgseca(k, g, t$sets, t$donor), colnames(k)[3])
  d <- t$donor; d[colnames(k)[5]] <- NA
  expect_error(scgseca(k, t$cohort, t$sets, d), colnames(k)[5])
})

test_that("shift gives the direction of a set, counting not-expressed genes", {
  up <- toy(1, shift = 3); r <- suppressWarnings(scgseca(toy_classes(up$tpm), up$cohort, up$sets, up$donor, n_perm = 50))
  expect_gt(r$shift[r$set == "s1"], 0); expect_true(all(is.finite(r$shift)))
  dn <- toy(1, shift = 1 / 3); r <- suppressWarnings(scgseca(toy_classes(dn$tpm), dn$cohort, dn$sets, dn$donor, n_perm = 50))
  expect_lt(r$shift[r$set == "s1"], 0)
})

test_that("cohort must be a factor so that X (level 2) and the sign of shift are explicit", {
  t <- toy(1); k <- toy_classes(t$tpm)
  expect_error(scgseca(k, setNames(as.character(t$cohort), names(t$cohort)), t$sets, t$donor), "factor")
})

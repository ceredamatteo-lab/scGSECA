base_counts <- function() {
  set.seed(10)
  m <- matrix(rpois(1000 * 160, 20), 1000, dimnames = list(paste0("g", 1:1000), paste0("c", 1:160)))
  list(counts = m, donor = setNames(rep(paste0("d", 1:4), each = 40), colnames(m)))
}
b <- base_counts()
mk <- function(scenario, seed = 1) make_case(b$counts, b$donor, scenario, lfc = 1, set_size = 50, seed = seed)
alt_genes <- function(cs) unique(unlist(cs$sets[cs$altered]))

test_that("cohorts are split evenly within donors", {
  cs <- mk("null")
  expect_true(all(table(cs$donor, cs$cohort[names(cs$donor)]) == 20))
  expect_equal(levels(cs$cohort), c("Y", "X"))
})

test_that("null changes nothing", {
  cs <- mk("null"); expect_identical(cs$counts, b$counts); expect_length(cs$altered, 0)
})

test_that("uniform halves altered genes in X only", {
  cs <- mk("uniform"); g <- alt_genes(cs); x <- names(cs$cohort)[cs$cohort == "X"]; y <- setdiff(colnames(cs$counts), x)
  r <- sum(cs$counts[g, x]) / sum(cs$counts[g, y])
  expect_gt(r, .45); expect_lt(r, .55)
  expect_identical(cs$counts[setdiff(rownames(b$counts), g), ], b$counts[setdiff(rownames(b$counts), g), ])
  expect_identical(cs$counts[, y], b$counts[, y]); expect_length(cs$altered, 10)
})

test_that("cells changes a quarter of the X cells of each donor", {
  cs <- mk("cells"); changed <- colSums(cs$counts != b$counts) > 0
  x <- setNames(cs$cohort == "X", names(cs$cohort))
  expect_true(all(tapply(changed[names(x)][x], cs$donor[names(x)][x], sum) == 5))
  expect_false(any(changed[names(x)][!x]))
})

test_that("both lowers half the genes in X and half in Y", {
  cs <- mk("both"); g <- alt_genes(cs); x <- names(cs$cohort)[cs$cohort == "X"]; y <- setdiff(colnames(cs$counts), x)
  r <- sum(cs$counts[g, x]) / sum(cs$counts[g, y])
  expect_gt(r, .95); expect_lt(r, 1.05)
  expect_lt(sum(cs$counts[g, ]), .8 * sum(b$counts[g, ]))
})

test_that("depth halves every gene in X", {
  cs <- mk("depth"); x <- names(cs$cohort)[cs$cohort == "X"]
  r <- sum(cs$counts[, x]) / sum(b$counts[, x]); expect_gt(r, .48); expect_lt(r, .52)
})

test_that("altered sets are disjoint and null sets avoid their genes", {
  cs <- mk("uniform"); g <- alt_genes(cs)
  expect_equal(length(g), 10 * 50)
  expect_length(intersect(g, unlist(cs$sets[setdiff(names(cs$sets), cs$altered)])), 0)
})

test_that("a seed repeats exactly and different seeds differ", {
  expect_identical(mk("cells", 3), mk("cells", 3))
  expect_false(identical(mk("cells", 3)$cohort, mk("cells", 4)$cohort))
})

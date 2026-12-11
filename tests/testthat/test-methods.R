fixture <- local({
  set.seed(20); ng <- 2000; donor <- setNames(rep(paste0("d", 1:4), each = 40), paste0("c", 1:160))
  mu <- exp(ifelse(runif(ng) < .5, rnorm(ng, -1), rnorm(ng, 2.5))) * matrix(2^rnorm(ng * 4, 0, .4), ng)[, rep(1:4, each = 40)]
  m <- matrix(rnbinom(length(mu), mu = mu, size = 2), ng, dimnames = list(paste0("g", 1:ng), names(donor)))
  list(counts = m, donor = donor, lengths = setNames(exp(rnorm(ng, 8, .7)), rownames(m)))
})
case <- make_case(fixture$counts, fixture$donor, "uniform", lfc = 2, set_size = 50, seed = 1)

test_that("every method returns one valid p-value per set and finds the altered sets", {
  for (nm in names(METHODS)) {
    p <- METHODS[[nm]](case, fixture$lengths)
    expect_equal(names(p), names(case$sets), label = nm)
    expect_false(anyNA(p), label = nm)
    expect_true(all(p >= 0 & p <= 1), label = nm)
    expect_lt(median(p[case$altered]), .02, label = nm)
  }
})

test_that("results do not depend on cell order", {
  o <- sample(colnames(case$counts)); shuffled <- case; shuffled$counts <- case$counts[, o]
  for (nm in names(METHODS))
    expect_equal(METHODS[[nm]](shuffled, fixture$lengths), METHODS[[nm]](case, fixture$lengths),
                 tolerance = 1e-8, label = nm)
})

test_that("the expected methods are all present", {
  expect_setequal(names(METHODS), c("scgseca", "scgseca_quantile", "ucell", "aucell",
                                    "ucell_set", "aucell_set", "fry_mixed"))
})

test_that("competitors use as many permutations as scGSECA", {
  expect_equal(n_perm_for(100), 2000); expect_equal(n_perm_for(10), 1000)
})

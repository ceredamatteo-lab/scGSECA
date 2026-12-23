test_that("percell_grid has the spec's rows", {
  g <- percell_grid()
  expect_equal(nrow(g), 192L)
  expect_equal(sum(g$study %in% c("switch", "switch_loss")), 72L)
  expect_equal(sort(unique(g$gamma[g$study == "switch"])), c(0.1, 0.25, 0.5))
  expect_equal(range(g$seed[g$study == "null"]), c(7001, 7010))
  expect_equal(range(g$seed[g$study == "switch_loss"]), c(10001, 10003))
  expect_false(anyDuplicated(do.call(paste, g)) > 0)
})

test_that("PERCELL_METHODS return p for every set, named", {
  g <- paste0("g", 1:300); set.seed(1)
  fit <- list(cells = data.frame(cell = paste0("r", 1:4), donor = c("dA", "dA", "dB", "dB"), type = "A", nu = .3,
                                 bimodal = TRUE, mu1 = 2.5, s1 = .6, mu2 = 7, s2 = 1, lambda = .6, mu = 4.5, s = 2.2),
              q = matrix(runif(300, .1, .9), 1, dimnames = list("A", g)),
              n = matrix(runif(300, .1, .4), 1, dimnames = list("A", g)), pool = g, ref_mu1 = 2.5)
  cs <- make_percell_case(fit, "switch", P = 25, beta = .25, gamma = .5, n_donor = 2, n_cell = 15, seed = 1, n_sets = 40)
  for (m in names(PERCELL_METHODS)) {
    p <- PERCELL_METHODS[[m]](cs, fit$ref_mu1)
    expect_identical(names(p), names(cs$sets)); expect_true(all(p > 0 & p <= 1))
  }
  expect_false(is.null(attr(PERCELL_METHODS$scgseca(cs, fit$ref_mu1), "result")))
})

test_that("the verdict needs two realism-passing datasets", {
  r <- expand.grid(dataset = c("a", "b", "c"), study = c("null", "switch"), method = c("scgseca", "ucell_set", "aucell_set"),
                   stringsAsFactors = FALSE)
  r$P <- 25; r$n_donor <- 6; r$n_cell <- 30
  r$fpr <- 0.05; r$power <- ifelse(r$method == "scgseca", 0.6, 0.4)
  v <- percell_verdict(r, realism_pass = c(a = TRUE, b = TRUE, c = FALSE))
  expect_true(v$calibrated); expect_true(v$advantage)
  expect_false(percell_verdict(r, realism_pass = c(a = TRUE, b = FALSE, c = FALSE))$advantage)
  r$power[r$dataset == "b" & r$method == "scgseca"] <- 0.45
  expect_false(percell_verdict(r, realism_pass = c(a = TRUE, b = TRUE, c = TRUE))$advantage)
})

test_that("the verdict is FALSE, not an error, when no dataset passes the realism gate", {
  r <- expand.grid(dataset = "a", study = c("null", "switch"), method = c("scgseca", "ucell_set", "aucell_set"),
                   stringsAsFactors = FALSE)
  r$P <- 25; r$n_donor <- 6; r$n_cell <- 30; r$fpr <- 0.05; r$power <- 0.5
  v <- percell_verdict(r, realism_pass = c(a = FALSE))
  expect_false(v$calibrated); expect_false(v$advantage)
})

test_that("paired_by_seed compares methods case by case with the SE over seeds", {
  r <- expand.grid(study = "switch", P = c(25, 100), beta = .05, gamma = .1, seed = 1:3,
                   method = c("scgseca", "ucell_set"), stringsAsFactors = FALSE)
  d <- c(.1, .3, 0, 0, -.1, -.1)                       # seed means .2, 0, -.1
  r$power <- c(.5 + d, rep(.5, 6))
  p <- paired_by_seed(r[sample(nrow(r)), ])
  expect_equal(p$mean, mean(c(.2, 0, -.1))); expect_equal(p$se, sd(c(.2, 0, -.1)) / sqrt(3))
  expect_equal(c(p$wins, p$ties, p$losses, p$seeds), c(2, 2, 2, 3))
})

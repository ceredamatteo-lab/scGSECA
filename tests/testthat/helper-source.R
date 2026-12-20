# Source the scGSECA single-cell files relative to the repository root.
# testthat runs helpers with the working directory set to tests/testthat.
local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
  files <- c("Scripts/R/sc_classes.R", "Scripts/R/sc_mixture.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R", "Scripts/R/sc_ecmap.R", "Scripts/R/contrasts.R",
             "Scripts/benchmark/implant.R", "Scripts/benchmark/methods.R",
             "Scripts/benchmark/datasets.R", "Scripts/benchmark/decide.R",
             "Scripts/applications/app_helpers.R",
             "Scripts/simulation/fit.R", "Scripts/simulation/simulate.R", "Scripts/simulation/metrics.R",
             "Scripts/simulation/percell/fit_percell.R", "Scripts/simulation/percell/simulate_percell.R",
             "Scripts/simulation/percell/methods_percell.R")
  for (f in file.path(root, files)) if (file.exists(f)) sys.source(f, envir = globalenv())
})

# Synthetic TPM: nd donors, nc cells per cohort per donor, cohorts Y (first level) and X.
toy <- function(seed, nd = 4, nc = 30, ng = 2000, depth = 1, shift = 1) {
  set.seed(seed); donor <- rep(paste0("d", 1:nd), each = 2 * nc); names(donor) <- paste0("c", seq_along(donor))
  cohort <- setNames(factor(rep(rep(c("Y", "X"), each = nc), nd), levels = c("Y", "X")), names(donor))
  mu <- exp(ifelse(runif(ng) < .5, rnorm(ng, -1), rnorm(ng, 2.5))) * matrix(2^rnorm(ng * nd, 0, .4), ng)[, rep(1:nd, each = 2 * nc)]
  sets <- setNames(lapply(1:40, function(i) sample(paste0("g", 1:ng), 50)), paste0("s", 1:40))
  rownames(mu) <- paste0("g", 1:ng); mu[, cohort == "X"] <- mu[, cohort == "X"] * depth
  mu[sets$s1, cohort == "X"] <- mu[sets$s1, cohort == "X"] * shift
  y <- matrix(rnbinom(length(mu), mu = mu, size = 2), ng, dimnames = list(rownames(mu), names(donor)))
  r <- y / exp(rnorm(ng, 8, .7)); list(tpm = t(t(r) / colSums(r)) * 1e6, donor = donor, cohort = cohort, sets = sets)
}

# Classes for a toy matrix, cached on disk by content: fitting is slow and the
# same toy matrices recur across tests and runs. The cache is git-ignored.
toy_classes <- function(tpm) {
  dir <- file.path(testthat::test_path(), "_classcache"); dir.create(dir, showWarnings = FALSE)
  f <- tempfile(); saveRDS(tpm, f, compress = FALSE)
  path <- file.path(dir, paste0("quantile-v1-", unname(tools::md5sum(f)), ".rds")); unlink(f)
  if (file.exists(path)) return(readRDS(path))
  k <- assign_classes(tpm, cores = 2); saveRDS(k, path); k
}

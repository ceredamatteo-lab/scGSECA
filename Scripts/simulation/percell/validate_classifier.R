#!/usr/bin/env Rscript
# Per-cell study (spec 2026-12-20), validation gate C: the deterministic classifier (Scripts/R/sc_mixture.R)
# against the reference procedure with mixtools::normalmixEM (random starts, as the legacy code), with the
# same rule and the same fixes. On 300 real cells (seed 20261220): gene-class agreement >= 0.99 and
# unimodal/bimodal agreement >= 0.95.
#   Rscript Scripts/simulation/percell/validate_classifier.R <dataset> <out_dir> [cores]

classes_mixtools_cell <- function(v, ref_mu1, nboot = 10, seed = 1) {
  k <- setNames(integer(length(v)), names(v))
  ex <- which(v >= NE_TPM); if (!length(ex)) return(list(k = k, bimodal = FALSE))
  x <- log2(v[ex])
  fit <- function(xx, mu = NULL) {
    f <- tryCatch(mixtools::normalmixEM(xx, k = 2, mu = mu, maxit = 2000, epsilon = 1e-8),
                  error = function(e) NULL)                       # legacy: a failed fit is skipped
    if (is.null(f)) return(NULL)
    o <- order(f$mu)
    list(mu = f$mu[o], sigma = f$sigma[o], lambda = f$lambda[o], loglik = f$loglik, post = f$posterior[, o, drop = FALSE])
  }
  bim <- FALSE; mus <- NULL
  if (length(x) >= MIN_EXPRESSED && length(unique(x)) >= 5) {
    votes <- logical(nboot); mm <- matrix(NA_real_, nboot, 2)
    for (b in seq_len(nboot)) {
      set.seed(seed + b); xb <- sample(x, replace = TRUE)
      for (t in 1:10) {
        f <- utils::capture.output(ff <- fit(xb))
        if (!is.null(ff) && passes(ff)) { votes[b] <- bic2(ff, length(xb)) < bic1(xb); mm[b, ] <- ff$mu; break }
      }
    }
    bim <- sum(votes) > nboot / 2
    if (bim) mus <- colMeans(mm[votes, , drop = FALSE])
  }
  if (!bim) { k[ex] <- if (mean(x) < ref_mu1) 1L else 2L; return(list(k = k, bimodal = FALSE)) }
  # the final fit keeps the best of six starts by log-likelihood (the vote's means and five random starts),
  # as EM is ordinarily used: a single random start can stop at a worse local optimum
  fits <- list()
  invisible(utils::capture.output(fits[[1]] <- fit(x, mus)))
  for (r in 1:5) { set.seed(seed + 100 + r); invisible(utils::capture.output(fits[[r + 1]] <- fit(x))) }
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) stop("classes_mixtools_cell: final fit failed")
  f <- fits[[which.max(vapply(fits, `[[`, numeric(1), "loglik"))]]
  cl <- rep(2L, length(x))
  cl[f$post[, 1] >= POSTERIOR_CUTOFF] <- 1L
  cl[f$post[, 2] >= POSTERIOR_CUTOFF] <- 3L
  cl[x < f$mu[1]] <- 1L
  cl[x > f$mu[2]] <- 3L
  he <- cl == 3L
  if (any(he)) cl[he] <- 3L + findInterval(x[he], stats::quantile(x[he], c(.25, .5, .75), names = FALSE), left.open = TRUE)
  k[ex] <- cl
  list(k = k, bimodal = TRUE)
}

validate_classifier <- function(tpm, ref_mu1, n_cells = 300, seed = 20261220, cores = 1) {
  cells <- with_seed(seed, sample(colnames(tpm), min(n_cells, ncol(tpm))))
  res <- parallel::mclapply(cells, function(cl) {
    a <- classes_mixtools_cell(tpm[, cl], ref_mu1)
    b <- classes_mixture_cell(tpm[, cl], ref_mu1)
    ex <- tpm[, cl] >= NE_TPM
    c(gene_agree = mean(a$k[ex] == b[ex]), call_agree = as.numeric(a$bimodal == cell_call(log2(tpm[ex, cl]))$bimodal))
  }, mc.cores = cores)
  m <- do.call(rbind, res)
  data.frame(cells = length(cells), gene_agreement = mean(m[, "gene_agree"]), call_agreement = mean(m[, "call_agree"]),
             pass = mean(m[, "gene_agree"]) >= 0.99 && mean(m[, "call_agree"]) >= 0.95)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_mixture.R", "Scripts/benchmark/methods.R", "Scripts/benchmark/datasets.R",
              "Scripts/simulation/percell/fit_percell.R")) source(f)
  ds <- args[1]; out <- args[2]; cores <- if (length(args) > 2) as.integer(args[3]) else 1L
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  d <- load_dataset_typed(ds)
  fitf <- file.path(out, paste0("fit_", ds, ".rds"))
  fit <- if (file.exists(fitf)) readRDS(fitf) else { f <- fit_percell(d$tpm, d$donor, d$type, cores); saveRDS(f, fitf); f }
  v <- validate_classifier(d$tpm[fit$pool, ], fit$ref_mu1, cores = cores)
  v <- cbind(dataset = ds, v)
  utils::write.csv(v, file.path(out, paste0("validation_", ds, ".csv")), row.names = FALSE)
  print(v)
}

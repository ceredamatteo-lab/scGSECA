# scGSECA, per-cell mixture classes (spec 2026-12-20): the legacy per-cell procedure
# (Scripts/legacy/scPreprocessing_config.R, scGSECA_bimodal_config.R) with its known errors fixed:
#   (i)   the one-component BIC has the 2 log n penalty (legacy: 2 log 1 = 0);
#   (ii)  a unimodal cell's expressed genes are one class: LE if the cell's mean is below ref_mu1
#         (median mu1 of the dataset's bimodal cells), else ME (legacy: 16 % bins, four called HE);
#   (iii) EM is deterministic (quantile starts, seeded bootstraps); a failed fit is an error.
# Kept: unimodal/bimodal by majority over nboot bootstrap rounds; a two-component fit counts only if
# m1 + s1 < m2 and both lambda > 0.1 (at most 10 starts per round); the final fit starts from the
# vote's mean m1, m2 (and keeps the best log-likelihood over that and the fixed starts); posterior cut-off 0.8;
# HE split at its quartiles.
# Classes: 0 NE (TPM < 1), 1 LE, 2 ME, 3..6 HE1..HE4.

NE_TPM <- 1
POSTERIOR_CUTOFF <- 0.8
MIN_EXPRESSED <- 50
STARTS <- list(c(.25, .75), c(.2, .8), c(.3, .7), c(.15, .85), c(.35, .65),
               c(.1, .9), c(.4, .6), c(.2, .7), c(.3, .8), c(.1, .6))

# Two-component Gaussian EM on x, started at means `mu` (sd from the pooled spread).
em2 <- function(x, mu = stats::quantile(x, c(.25, .75), names = FALSE), iter = 2000, tol = 1e-8) {
  n <- length(x); s <- rep(max(stats::sd(x) / 2, 1e-2), 2); lam <- c(.5, .5); mu <- sort(mu)
  ll_old <- -Inf
  for (i in seq_len(iter)) {
    d <- cbind(lam[1] * stats::dnorm(x, mu[1], s[1]), lam[2] * stats::dnorm(x, mu[2], s[2]))
    tot <- pmax(rowSums(d), .Machine$double.xmin)
    ll <- sum(log(tot)); post <- d / tot
    nk <- pmax(colSums(post), 1e-8)
    lam <- nk / n
    mu <- colSums(post * x) / nk
    s <- sqrt(pmax(colSums(post * (x - rep(mu, each = n))^2) / nk, 1e-4))
    if (abs(ll - ll_old) < tol) break               # absolute, as mixtools::normalmixEM(epsilon = 1e-8)
    ll_old <- ll
  }
  d <- cbind(lam[1] * stats::dnorm(x, mu[1], s[1]), lam[2] * stats::dnorm(x, mu[2], s[2]))
  tot <- pmax(rowSums(d), .Machine$double.xmin)
  o <- order(mu)
  list(mu = mu[o], sigma = s[o], lambda = lam[o], loglik = sum(log(tot)), post = (d / tot)[, o, drop = FALSE])
}

# The final fit: the best log-likelihood over the vote's means and the fixed quantile starts
# (a single start can stop at a worse local optimum, which moves the whole LE/HE split).
best_em2 <- function(x, mu) {
  starts <- c(list(mu), lapply(STARTS, function(s) stats::quantile(x, s, names = FALSE)))
  fits <- lapply(starts, function(m) em2(x, m))
  fits[[which.max(vapply(fits, `[[`, numeric(1), "loglik"))]]
}

bic1 <- function(x) {
  s <- sqrt(mean((x - mean(x))^2))
  2 * log(length(x)) - 2 * sum(stats::dnorm(x, mean(x), s, log = TRUE))
}
bic2 <- function(fit, n) 5 * log(n) - 2 * fit$loglik

passes <- function(f) f$mu[1] + f$sigma[1] < f$mu[2] && all(f$lambda > 0.1)

# Unimodal or bimodal, by majority over bootstrap rounds; mu = mean m1, m2 of the passing fits.
cell_call <- function(x, nboot = 10, seed = 1) {
  if (length(x) < MIN_EXPRESSED || length(unique(x)) < 5) return(list(bimodal = FALSE, mu = c(NA_real_, NA_real_)))
  votes <- logical(nboot); mus <- matrix(NA_real_, nboot, 2)
  for (b in seq_len(nboot)) {
    xb <- with_seed(seed + b, sample(x, replace = TRUE))
    for (st in STARTS) {
      f <- em2(xb, stats::quantile(xb, st, names = FALSE))
      if (passes(f)) { votes[b] <- bic2(f, length(xb)) < bic1(xb); mus[b, ] <- f$mu; break }
    }
  }
  bim <- sum(votes) > nboot / 2
  list(bimodal = bim, mu = if (bim) colMeans(mus[votes, , drop = FALSE]) else c(NA_real_, NA_real_))
}

# One per-cell fit: the unimodal/bimodal call, the parameters (log2 TPM scale), and for each gene the
# posterior of the high component (NA where the gene is NE or the cell is unimodal).
mixture_cell <- function(v, nboot = 10, seed = 1) {
  ex <- which(v >= NE_TPM); x <- log2(v[ex]); call <- cell_call(x, nboot, seed)
  par <- list(nu = mean(v < NE_TPM), bimodal = call$bimodal, mu1 = NA_real_, s1 = NA_real_, mu2 = NA_real_,
              s2 = NA_real_, lambda = NA_real_, mu = if (length(x)) mean(x) else NA_real_,
              s = if (length(x) > 1) stats::sd(x) else NA_real_)
  p_he <- setNames(rep(NA_real_, length(v)), names(v)); post <- NULL
  if (call$bimodal) {
    f <- best_em2(x, call$mu)
    par[c("mu1", "s1", "mu2", "s2", "lambda")] <- list(f$mu[1], f$sigma[1], f$mu[2], f$sigma[2], f$lambda[1])
    p_he[ex] <- f$post[, 2]; post <- f$post
  }
  list(par = par, p_he = p_he, post = post, ex = ex, x = x)
}

fit_cell <- function(v, nboot = 10, seed = 1) mixture_cell(v, nboot, seed)$par

# Classes from a fit: the legacy rule for bimodal cells, LE/ME by ref_mu1 for unimodal cells.
classes_from_fit <- function(m, v, ref_mu1) {
  k <- setNames(integer(length(v)), names(v))
  ex <- m$ex; x <- m$x; if (!length(ex)) return(k)
  if (!m$par$bimodal) { k[ex] <- if (mean(x) < ref_mu1) 1L else 2L; return(k) }
  cl <- rep(2L, length(x))                        # legacy assignToComp2, in its order
  cl[m$post[, 1] >= POSTERIOR_CUTOFF] <- 1L
  cl[m$post[, 2] >= POSTERIOR_CUTOFF] <- 3L
  cl[x < m$par$mu1] <- 1L
  cl[x > m$par$mu2] <- 3L
  he <- cl == 3L
  if (any(he)) {
    q <- stats::quantile(x[he], c(.25, .5, .75), names = FALSE)
    cl[he] <- 3L + findInterval(x[he], q, left.open = TRUE)
  }
  k[ex] <- cl
  k
}

classes_mixture_cell <- function(v, ref_mu1, nboot = 10, seed = 1) classes_from_fit(mixture_cell(v, nboot, seed), v, ref_mu1)

# Normal parameters (mean, sd) whose truncation below 0 has mean m and sd s: the per-cell fits are made on
# values >= log2(1) = 0, so the fitted moments are those of a truncated distribution.
detrunc <- function(m, s) {
  mom <- function(p) {
    a <- (0 - p[1]) / p[2]; z <- max(1 - stats::pnorm(a), 1e-300); lam <- stats::dnorm(a) / z
    c(p[1] + p[2] * lam, p[2] * sqrt(max(1 + a * lam - lam^2, 1e-12)))
  }
  if (m / s > 6) return(c(m, s))
  o <- stats::optim(c(m, s), function(p) if (p[2] <= 0) 1e10 else sum((mom(p) - c(m, s))^2),
                    control = list(reltol = 1e-14, maxit = 5000))
  if (o$value > 1e-8) o <- stats::optim(o$par, function(p) if (p[2] <= 0) 1e10 else sum((mom(p) - c(m, s))^2),
                                        method = "BFGS", control = list(reltol = 1e-14, maxit = 5000))
  o$par
}

classes_mixture <- function(tpm, ref_mu1, cores = 1, nboot = 10, seed = 1) {
  cols <- parallel::mclapply(seq_len(ncol(tpm)), function(j) classes_mixture_cell(tpm[, j], ref_mu1, nboot, seed),
                             mc.cores = cores)
  k <- do.call(cbind, cols); dimnames(k) <- dimnames(tpm); storage.mode(k) <- "integer"; k
}

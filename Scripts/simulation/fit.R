# Simulation: fit Smart-seq read-count parameters to a real dataset (spec 2026-12-13, amended).
#
# Two-part model of a cell's count for gene g:
#   count  ~ NB(mean = L_c * mu_g / 1e6 * exp(offset_donor,g), size = 1 / phi_g)
#   then dropped to 0 with probability drop_prob(mu_g, x0 + e_c), e_c ~ N(0, tau^2) a per-cell capture offset.
# Parameters:
#   mu      per-million mean before dropout, from the detected counts (zero-truncated NB moments)
#   phi     NB dispersion from the detected counts, loess-trended on log mu, floor 0.01
#   drop    logistic dropout c(k, x0), k > 0: P(drop) = 1 / (1 + exp(k * (log mu - x0))), least squares on the
#           share of NB-positive counts that are missing
#   tau     SD of the per-cell x0 offset; tau and a shift of x0 are set so that simulated cells match the real
#           median and IQR of detected genes per cell (moment matching on the data, before any method runs)
#   lib     library sizes before dropout, to sample from
#   sigma_d SD of donor log-mean offsets (between-donor variance minus sampling variance), floor 0.05
#   pool    genes detected in >= 10% of cells (gene-set universe)

drop_prob <- function(mu, drop) 1 / (1 + exp(drop[["k"]] * (log(mu) - drop[["x0"]])))

# Expected NB zero fraction per gene, averaged over the given library sizes.
nb_zero <- function(mu, phi, lib) {
  m <- outer(mu / 1e6, lib)
  rowMeans((1 + phi * m)^(-1 / phi))
}

# Mean and dispersion of an NB from the mean and variance of its positive values (zero-truncated moments).
# Bounded and damped so very overdispersed genes converge: 0.01 <= phi <= 100, mu >= 0.1% of the positive mean.
truncated_nb <- function(mpos, vpos, iter = 100) {
  phi <- pmin(pmax((vpos - mpos) / mpos^2, 0.01), 100); mu <- mpos
  for (i in seq_len(iter)) {
    p0 <- (1 + phi * mu)^(-1 / phi)
    mu <- (mu + pmax(mpos * (1 - p0), 1e-3 * mpos)) / 2
    phi <- (phi + pmin(pmax(((vpos + mpos^2) * (1 - p0) - mu) / mu^2 - 1, 0.01), 100)) / 2
  }
  list(mu = mu, phi = phi)
}

fit_sim_params <- function(counts, donor, lengths, calibrate_cells = TRUE) {
  keep <- rownames(counts)[rowSums(counts > 0) >= 3 & rownames(counts) %in% names(lengths)]
  y <- counts[keep, , drop = FALSE]
  donor <- donor[colnames(y)]
  lib <- colSums(y); s <- lib / mean(lib)
  z <- t(t(y) / s)                                                      # counts at the mean library size
  pos <- z > 0; npos <- rowSums(pos)
  mpos <- rowSums(z * pos) / npos
  vpos <- (rowSums(z^2 * pos) - npos * mpos^2) / pmax(npos - 1, 1)
  tn <- truncated_nb(mpos, pmax(vpos, mpos * 1.0001))
  m <- tn$mu                                                            # pre-dropout mean at the mean library
  ok <- npos >= 10 & is.finite(tn$phi)
  fit <- stats::loess(log(tn$phi[ok]) ~ log(m[ok]), span = 0.5, degree = 1)
  lm <- pmin(pmax(log(m), min(log(m[ok]))), max(log(m[ok])))
  phi <- setNames(pmax(exp(stats::predict(fit, lm)), 0.01), keep)
  mu <- setNames(m / sum(m) * 1e6, keep)                                # composition before dropout
  lib_pre <- lib * sum(m) / colSums(z)                                  # totals before dropout

  nb0 <- nb_zero(mu, phi, lib_pre)
  p_hat <- pmin(pmax(1 - (npos / ncol(y)) / (1 - nb0), 0), 1)          # NB-positive counts that are missing
  loss <- function(par) sum((p_hat - drop_prob(mu, c(k = par[1], x0 = par[2])))^2)
  o <- stats::optim(c(1, stats::median(log(mu))), loss, method = "L-BFGS-B", lower = c(0.01, -20), upper = c(10, 20))
  drop <- c(k = o$par[1], x0 = o$par[2])

  sigma_d <- 0.05
  ds <- sort(unique(donor))
  if (length(ds) >= 2) {
    hi <- mu >= stats::median(mu)
    nd <- table(donor)[ds]
    dm <- sapply(ds, function(d) rowMeans(z[hi, donor == d, drop = FALSE]))
    between <- apply(log(dm + 1e-8), 1, stats::var)
    samp <- rowMeans(sapply(ds, function(d) (1 / m[hi] + phi[hi]) / nd[[d]]))
    sigma_d <- max(sqrt(max(stats::median(between - samp), 0)), 0.05)
  }
  pool <- keep[rowMeans(y > 0) >= 0.1]
  p <- list(mu = mu, phi = phi, drop = drop, tau = 0, lib = unname(lib_pre), sigma_d = sigma_d,
            lengths = lengths[keep], pool = pool)
  if (calibrate_cells) p <- calibrate_cells(p, colSums(y > 0), length(ds), round(stats::median(table(donor))))
  p
}

# Set tau (spread) and shift x0 (centre) so simulated detected genes per cell match the real median and IQR.
calibrate_cells <- function(p, real_det, n_donor, cells_per_donor, seed = 7) {
  n_cell <- max(10, min(50, round(cells_per_donor / 2)))
  det <- function(tau, dx) {
    q <- p; q$tau <- tau; q$drop[["x0"]] <- p$drop[["x0"]] + dx
    colSums(simulate_counts(q, max(n_donor, 1), n_cell, seed = seed)$counts > 0)
  }
  centre <- function(tau) {                       # x0 shift matching the real median (detection falls as x0 rises)
    target <- stats::median(real_det)
    if (stats::median(det(tau, 0)) > target) bisect(function(dx) -stats::median(det(tau, dx)), -target, 0, 1, tol = 0.01)
    else -bisect(function(u) stats::median(det(tau, -u)), target, 0, 1, tol = 0.01)
  }
  p$tau <- bisect(function(tau) stats::IQR(det(tau, centre(tau))), stats::IQR(real_det), 0, 0.5, tol = 0.01)
  p$drop[["x0"]] <- p$drop[["x0"]] + centre(p$tau)
  p
}

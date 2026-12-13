# Simulation: fit Smart-seq read-count parameters to a real dataset (spec 2026-12-13, amended).
#
# Two-part model of a cell's count for gene g:
#   count  ~ NB(mean = L_c * mu_g / 1e6 * exp(offset_donor,g), size = 1 / phi_g)
#   then dropped to 0 with probability plogis(drop_logit_g + e_c), e_c ~ N(0, tau^2) a per-cell capture offset.
# Parameters:
#   mu      per-million mean before dropout, from the detected counts (zero-truncated NB moments)
#   phi     NB dispersion from the detected counts, loess-trended on log mu, floor 0.01
#   drop_logit  per-gene logit of the share of NB-positive counts that are missing (on/off genes: Smart-seq
#               zeros are gene-specific, not a function of the mean), clipped to [0.001, 0.999]
#   tau     SD of the per-cell logit offset; tau and a common logit shift are set so simulated cells match the real
#           median and IQR of detected genes per cell (moment matching on the data, before any method runs)
#   lib     library sizes before dropout, to sample from
#   sigma_d SD of donor log-mean offsets (between-donor variance minus sampling variance), floor 0.05
#   pool    genes detected in >= 10% of cells (gene-set universe)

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

# Per-million mean at which an NB with dispersion phi is detected (count > 0) in a share `det` of cells
# with library sizes `lib` (bisection on log mean, vectorised over genes).
min_mean_for_detection <- function(det, phi, lib) {
  lo <- rep(log(1e-6), length(det)); hi <- rep(log(1e7), length(det))
  for (i in 1:60) {
    mid <- (lo + hi) / 2
    up <- 1 - nb_zero(exp(mid), phi, lib) < det
    lo[up] <- mid[up]; hi[!up] <- mid[!up]
  }
  exp((lo + hi) / 2)
}

# Largest dispersion (between 0.01 and phi) at which an NB with per-million mean pm is detected in a share det.
max_phi_for_detection <- function(det, pm, phi, lib) {
  lo <- rep(log(0.01), length(det)); hi <- log(pmax(phi, 0.01))
  for (i in 1:50) {
    mid <- (lo + hi) / 2
    ok <- 1 - nb_zero(pm, exp(mid), lib) >= det
    lo[ok] <- mid[ok]; hi[!ok] <- mid[!ok]
  }
  exp(lo)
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
  # A gene can be detected no more often than its NB allows. Where the fitted NB predicts fewer detections than
  # observed (by more than 2 sampling SEs and 2 points), first lower that gene's dispersion (keeping its mean, down to 0.01); if even that is short (low-count
  # genes), raise its mean until the NB alone gives the observed detection rate.
  det <- npos / ncol(y)
  pm <- m / mean(lib) * 1e6
  se <- sqrt(det * (1 - det) / ncol(y))                                 # binomial sampling error of det
  short <- 1 - nb_zero(pm, phi, lib) < det - pmax(2 * se, 0.02)          # shortfalls beyond sampling noise only
  if (any(short)) {
    phi[short] <- max_phi_for_detection(det[short], pm[short], phi[short], lib)
    still <- short & 1 - nb_zero(pm, phi, lib) < det - 1e-6
    if (any(still)) m[still] <- min_mean_for_detection(det[still], phi[still], lib) * mean(lib) / 1e6
  }
  mu <- setNames(m / sum(m) * 1e6, keep)                                # composition before dropout
  lib_pre <- lib * sum(m) / colSums(z)                                  # totals before dropout

  nb0 <- nb_zero(mu, phi, lib_pre)
  p_hat <- pmin(pmax(1 - (npos / ncol(y)) / (1 - nb0), 1e-3), 1 - 1e-3)  # NB-positive counts that are missing
  drop_logit <- setNames(stats::qlogis(p_hat), keep)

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
  p <- list(mu = mu, phi = phi, drop_logit = drop_logit, tau = 0, lib = unname(lib_pre), sigma_d = sigma_d,
            lengths = lengths[keep], pool = pool)
  if (calibrate_cells) p <- calibrate_cells(p, colSums(y > 0), length(ds), round(stats::median(table(donor))))
  p
}

# Set tau (spread) and a common logit shift (centre) so simulated detected genes per cell match the real median and IQR.
calibrate_cells <- function(p, real_det, n_donor, cells_per_donor, seed = 7) {
  n_cell <- max(10, min(50, round(cells_per_donor / 2)))
  det <- function(tau, dx) {
    q <- p; q$tau <- tau; q$drop_logit <- p$drop_logit + dx
    colSums(simulate_counts(q, max(n_donor, 1), n_cell, seed = seed)$counts > 0)
  }
  centre <- function(tau) {                       # logit shift matching the real median (detection falls as it rises)
    target <- stats::median(real_det)
    if (stats::median(det(tau, 0)) > target) bisect(function(dx) -stats::median(det(tau, dx)), -target, 0, 1, tol = 0.01)
    else -bisect(function(u) stats::median(det(tau, -u)), target, 0, 1, tol = 0.01)
  }
  p$tau <- bisect(function(tau) stats::IQR(det(tau, centre(tau))), stats::IQR(real_det), 0, 0.5, tol = 0.01)
  p$drop_logit <- p$drop_logit + centre(p$tau)
  p
}

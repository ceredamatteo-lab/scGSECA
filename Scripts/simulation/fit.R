# Simulation: fit Smart-seq read-count parameters to a real dataset (spec 2026-12-13).
#
# Model of a cell's count for gene g: NB(mean = L_c * mu_g / 1e6 * exp(offset_donor,g), size = 1 / phi_g),
# then each positive count dropped to 0 with probability drop_prob(mu_g). Parameters:
#   mu      per-million mean of library-normalised counts
#   phi     NB dispersion, method of moments, loess-trended on log mu, floor 0.01
#   drop    logistic dropout c(k, x0): P(drop) = 1 / (1 + exp(k * (log mu - x0))), least squares on the
#           excess of observed zeros over NB zeros
#   lib     library sizes (total counts per cell) to sample from
#   sigma_d SD of donor log-mean offsets (between-donor variance minus sampling variance), floor 0.05
#   pool    genes detected in >= 10% of cells (gene-set universe)

drop_prob <- function(mu, drop) 1 / (1 + exp(drop[["k"]] * (log(mu) - drop[["x0"]])))

# Expected NB zero fraction per gene, averaged over the given library sizes.
nb_zero <- function(mu, phi, lib) {
  m <- outer(mu / 1e6, lib)                                   # genes x cells means
  rowMeans((1 + phi * m)^(-1 / phi))
}

fit_sim_params <- function(counts, donor, lengths) {
  keep <- rownames(counts)[rowSums(counts > 0) >= 3 & rownames(counts) %in% names(lengths)]
  y <- counts[keep, , drop = FALSE]
  donor <- donor[colnames(y)]
  lib <- colSums(y)
  s <- lib / mean(lib)
  z <- t(t(y) / s)                                            # counts at the mean library size
  m <- rowMeans(z); v <- apply(z, 1, stats::var)
  phi_raw <- (v - m * mean(1 / s)) / m^2
  ok <- is.finite(phi_raw) & phi_raw > 0
  fit <- stats::loess(log(phi_raw[ok]) ~ log(m[ok]), span = 0.5, degree = 1)
  lm <- pmin(pmax(log(m), min(log(m[ok]))), max(log(m[ok])))    # loess does not extrapolate
  phi <- setNames(pmax(exp(stats::predict(fit, lm)), 0.01), keep)
  mu <- setNames(m / mean(lib) * 1e6, keep)

  nb0 <- nb_zero(mu, phi, lib)
  obs0 <- rowMeans(y == 0)
  p_hat <- pmin(pmax((obs0 - nb0) / (1 - nb0), 0), 1)
  loss <- function(par) sum((p_hat - drop_prob(mu, c(k = par[1], x0 = par[2])))^2)
  o <- stats::optim(c(1, stats::median(log(mu))), loss)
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
  list(mu = mu, phi = phi, drop = drop, lib = unname(lib), sigma_d = sigma_d, lengths = lengths[keep], pool = pool)
}

# Simulation: Smart-seq-like cells from fitted parameters, and benchmark cases (spec 2026-12-13).
# A case has the same fields as make_case() (counts, donor, cohort, sets, altered) plus `direction`
# (+1 up, -1 down) for altered sets, so Scripts/benchmark/methods.R runs on it unchanged.

STUDIES <- c("null", "sparsity_null", "fc", "dispersion", "fc_confounded", "dispersion_confounded")

# Counts for n_donor donors, each with n_cell Y cells and n_cell X cells (cells named d<i>_<Y|X><j>).
# mult, disp: per-gene multipliers of the mean and of the NB dispersion in X cells (named, default 1).
# x0_shift: added to the dropout midpoint x0 in X cells only; every cell also has a capture offset ~ N(0, tau^2).
simulate_counts <- function(params, n_donor, n_cell, mult = NULL, disp = NULL, x0_shift = 0, seed) {
  g <- names(params$mu)
  with_seed(seed, {
    cells <- unlist(lapply(seq_len(n_donor), function(i) c(sprintf("d%d_Y%03d", i, seq_len(n_cell)), sprintf("d%d_X%03d", i, seq_len(n_cell)))))
    donor <- setNames(sub("_.*", "", cells), cells)
    is_x <- grepl("_X", cells)
    off <- matrix(stats::rnorm(length(g) * n_donor, 0, params$sigma_d), length(g))
    lib <- sample(params$lib, length(cells), replace = TRUE)
    m <- outer(params$mu / 1e6, lib) * exp(off[, as.integer(sub("d", "", donor)), drop = FALSE])
    rownames(m) <- g
    size <- matrix(1 / params$phi, length(g), length(cells), dimnames = list(g, NULL))
    if (!is.null(mult)) m[names(mult), is_x] <- m[names(mult), is_x] * mult
    if (!is.null(disp)) size[names(disp), is_x] <- size[names(disp), is_x] / disp
    y <- matrix(stats::rnbinom(length(m), size = size, mu = m), length(g), dimnames = list(g, cells))
    eff <- stats::rnorm(length(cells), 0, if (is.null(params$tau)) 0 else params$tau) + ifelse(is_x, x0_shift, 0)
    pd <- 1 / (1 + exp(params$drop[["k"]] * (outer(log(params$mu), rep(1, length(cells))) -
                                              params$drop[["x0"]] - rep(eff, each = length(g)))))
    y[y > 0 & matrix(stats::runif(length(y)), nrow(y)) < pd] <- 0L
    storage.mode(y) <- "integer"
    list(counts = y, donor = donor, cohort = setNames(factor(ifelse(is_x, "X", "Y"), levels = c("Y", "X")), cells))
  })
}

# Shift of x0 in X cells that lowers their median detected genes by `target` (bisection, fixed seed).
calibrate_x0_shift <- function(params, target = 0.2, seed = 1, n_donor = 4, n_cell = 50) {
  loss <- function(sh) {
    s <- simulate_counts(params, n_donor, n_cell, x0_shift = sh, seed = seed)
    det <- colSums(s$counts > 0); x <- s$cohort == "X"
    1 - stats::median(det[x]) / stats::median(det[!x])
  }
  dir <- if (params$drop[["k"]] > 0) 1 else -1
  bisect(function(sh) loss(dir * sh), target, 0, 1) * dir
}

# Root of an increasing f(x) = target on x >= lo: the upper end doubles until it brackets the target.
bisect <- function(f, target, lo, hi, tol = 1e-3) {
  for (i in 1:40) { if (f(hi) >= target) break; lo <- hi; hi <- hi * 2 }
  for (i in 1:40) { mid <- (lo + hi) / 2; if (f(mid) < target) lo <- mid else hi <- mid; if (hi - lo < tol) break }
  (lo + hi) / 2
}

make_sim_case <- function(params, study, P, beta, gamma, fc = 1, Ds = 1, fcd = 1, x0_shift = 0,
                          n_donor = 6, n_cell = 30, seed, n_sets = 1000) {
  study <- match.arg(study, STUDIES)
  pool <- params$pool
  if (study %in% c("null", "sparsity_null")) beta <- 0
  if (beta > 0 && beta * n_sets * gamma * P > length(pool) / 2)
    n_sets <- floor(length(pool) / (2 * beta * gamma * P))            # spec: N lowered, beta kept
  n_alt <- round(beta * n_sets); n_ag <- round(gamma * P)
  with_seed(seed, {
    alt_genes <- sample(pool, n_alt * n_ag)
    rest <- setdiff(pool, alt_genes)
    alt_by_set <- split(alt_genes, rep(seq_len(n_alt), each = n_ag))
    sets <- c(lapply(alt_by_set, function(a) c(a, sample(rest, P - n_ag))),
              lapply(seq_len(n_sets - n_alt), function(i) sample(rest, P)))
    names(sets) <- sprintf("set%04d", seq_along(sets))
    altered <- names(sets)[seq_len(n_alt)]
    direction <- setNames(if (startsWith(study, "fc")) rep(c(1, -1), c(ceiling(n_alt / 2), floor(n_alt / 2))) else rep(1, n_alt), altered)
    mult <- disp <- NULL
    if (n_alt) {
      if (startsWith(study, "fc")) mult <- unlist(Map(function(a, d) setNames(rep(fc^d, length(a)), a), alt_by_set, direction))
      if (startsWith(study, "dispersion")) {
        mult <- setNames(rep(fcd, length(alt_genes)), alt_genes)
        disp <- setNames(rep(Ds, length(alt_genes)), alt_genes)
      }
      names(mult) <- sub("^[0-9]+\\.", "", names(mult))
    }
    shift <- if (study %in% c("sparsity_null", "fc_confounded", "dispersion_confounded")) x0_shift else 0
    sim <- simulate_counts(params, n_donor, n_cell, mult, disp, shift, seed = seed + 1e6)
    c(sim, list(sets = sets, altered = altered, direction = direction))
  })
}

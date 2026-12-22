# Per-cell study (spec 2026-12-20): cells simulated one at a time from per-cell fits of real cells.
# A simulated cell of type t in donor d takes the mixture parameters and NE fraction of a real cell of
# type t from the real donor that d is tied to. Each gene is NE with probability n[t, g] shifted per cell
# so that the cell's NE fraction matches; otherwise HE with probability q[t, g] (bimodal cells), and its
# log2 TPM is drawn from that component of the cell, truncated at log2(1) = 0, with the component's normal
# parameters chosen (detrunc) so that the truncated draws have the fitted mean and sd. No gene-level parameter.
# Altered set (X cells only): its switching genes move to the other component of each X cell (on: to HE,
# also from NE; off: HE to LE, NE stays NE); a gene already in the target class does not change.
# Unimodal cells: on = upper half of the cell's component, off = lower half.
# Detection loss (X only): an expressed gene becomes NE with probability plogis(loss_shift - 8 r),
# r its within-cell rank fraction (0 = lowest).

PERCELL_STUDIES <- c("null", "loss_null", "switch", "switch_loss")

# Generating parameters of a bimodal cell: the fitted parameters come from EM on values truncated at 0, and
# EM on a two-component mixture is itself biased (a wide high component takes the low component's upper
# tail). So the parameters to simulate from are those whose EM refit returns the fitted ones: start from
# the detruncated fit and correct by (fitted - refit), averaged over `reps` simulated cells, `iters` times.
gen_params <- function(par, n, iters = 3, reps = 3, seed = 1) {
  target <- c(par$mu1, par$s1, par$mu2, par$s2)
  g <- c(detrunc(par$mu1, par$s1), detrunc(par$mu2, par$s2))
  for (k in seq_len(iters)) {
    est <- rowMeans(vapply(seq_len(reps), function(r) with_seed(seed + 1000 * k + r, {
      hi <- stats::runif(n) > par$lambda
      x <- ifelse(hi, rtnorm(n, g[3], g[4], 0), rtnorm(n, g[1], g[2], 0))
      f <- best_em2(x, c(par$mu1, par$mu2)); c(f$mu[1], f$sigma[1], f$mu[2], f$sigma[2])
    }), numeric(4)))
    g <- g + (target - est); g[c(2, 4)] <- pmax(g[c(2, 4)], 0.05)
  }
  list(g_mu1 = g[1], g_s1 = g[2], g_mu2 = g[3], g_s2 = g[4])
}

# Normal parameters to draw a cell's components from: the calibrated ones when the fit has them.
cell_components <- function(p) {
  if (isTRUE(p$bimodal)) {
    if (!is.null(p$g_mu1) && !is.na(p$g_mu1)) return(list(lo = c(p$g_mu1, p$g_s1), hi = c(p$g_mu2, p$g_s2)))
    return(list(lo = detrunc(p$mu1, p$s1), hi = detrunc(p$mu2, p$s2)))
  }
  list(uni = detrunc(p$mu, p$s))
}

rtnorm <- function(n, mean, sd, lo = -Inf, hi = Inf) {
  a <- stats::pnorm(lo, mean, sd); b <- stats::pnorm(hi, mean, sd)
  stats::qnorm(a + (b - a) * stats::runif(n), mean, sd)
}

ne_shift <- function(p, nu) {
  nu <- min(max(nu, 1e-4), 1 - 1e-4); lp <- stats::qlogis(p)
  stats::uniroot(function(a) mean(stats::plogis(lp + a)) - nu, c(-30, 30))$root
}

simulate_percell <- function(fit, n_donor, n_cell, switch = NULL, loss_shift = -Inf, seed) {
  genes <- fit$pool; ng <- length(genes)
  real <- sort(unique(fit$cells$donor))
  tied <- setNames(real[(seq_len(n_donor) - 1) %% length(real) + 1], paste0("d", seq_len(n_donor)))
  p_type <- table(fit$cells$type) / nrow(fit$cells)
  base <- with_seed(seed, {
    out <- list()
    for (i in seq_len(n_donor)) {
      rd <- tied[[i]]; avail <- sort(unique(fit$cells$type[fit$cells$donor == rd]))
      pt <- p_type[avail] / sum(p_type[avail])
      types <- if (length(avail) == 1) rep(avail, n_cell) else sample(avail, n_cell, replace = TRUE, prob = pt)
      for (coh in c("Y", "X")) for (j in seq_len(n_cell)) {
        t <- types[j]; pick <- which(fit$cells$donor == rd & fit$cells$type == t)
        c0 <- fit$cells[pick[sample.int(length(pick), 1)], ]
        ne <- stats::runif(ng) < stats::plogis(stats::qlogis(fit$n[t, genes]) + ne_shift(fit$n[t, genes], c0$nu))
        cp <- cell_components(c0)
        if (c0$bimodal) {
          d1 <- cp$lo; d2 <- cp$hi
          hi <- stats::runif(ng) < fit$q[t, genes]
          v <- ifelse(hi, rtnorm(ng, d2[1], d2[2], 0), rtnorm(ng, d1[1], d1[2], 0))
        } else { hi <- rep(FALSE, ng); du <- cp$uni; v <- rtnorm(ng, du[1], du[2], 0) }
        v[ne] <- NA
        out[[length(out) + 1]] <- list(name = sprintf("d%d_%s%03d", i, coh, j), donor = paste0("d", i), cohort = coh,
                                       type = t, par = c0, v = v, hi = hi & !ne)
      }
    }
    out
  })
  nm <- vapply(base, `[[`, "", "name")
  m <- vapply(base, `[[`, numeric(ng), "v"); dimnames(m) <- list(genes, nm)
  is_x <- vapply(base, function(b) b$cohort == "X", TRUE)
  if (!is.null(switch)) {
    if (!length(switch$genes)) stop("simulate_percell: switch has no genes")
    idx <- match(switch$genes, genes); if (anyNA(idx)) stop("simulate_percell: switch genes outside the pool")
    dir <- switch$dir[switch$genes]
    with_seed(seed + 2e6, for (j in which(is_x)) {
      b <- base[[j]]; p <- b$par; v <- m[idx, j]
      cp <- cell_components(p)
      if (p$bimodal) {
        d1 <- cp$lo; d2 <- cp$hi
        on <- dir > 0 & !b$hi[idx]; off <- dir < 0 & b$hi[idx]
        v[on] <- rtnorm(sum(on), d2[1], d2[2], 0); v[off] <- rtnorm(sum(off), d1[1], d1[2], 0)
      } else {
        du <- cp$uni
        on <- dir > 0 & (is.na(v) | v <= p$mu); off <- dir < 0 & !is.na(v) & v > p$mu
        v[on] <- rtnorm(sum(on), du[1], du[2], max(p$mu, 0)); v[off] <- rtnorm(sum(off), du[1], du[2], 0, max(p$mu, 1e-6))
      }
      m[idx, j] <- v
    })
  }
  if (is.finite(loss_shift)) with_seed(seed + 3e6, for (j in which(is_x)) {
    ex <- which(!is.na(m[, j])); r <- (rank(m[ex, j], ties.method = "first") - 1) / max(length(ex) - 1, 1)
    m[ex[stats::runif(length(ex)) < stats::plogis(loss_shift - 8 * r)], j] <- NA
  })
  tpm <- 2^m; tpm[is.na(tpm)] <- 0
  out <- list(tpm = tpm, donor = setNames(vapply(base, `[[`, "", "donor"), nm),
              cohort = setNames(factor(ifelse(is_x, "X", "Y"), levels = c("Y", "X")), nm),
              type = setNames(vapply(base, `[[`, "", "type"), nm))
  attr(out, "tied") <- tied
  out
}

# Loss shift that lowers X cells' median detected genes by `target` (bisection, fixed seed).
calibrate_loss <- function(fit, target = 0.2, seed = 1, n_donor = 4, n_cell = 50) {
  loss <- function(sh) {
    s <- simulate_percell(fit, n_donor, n_cell, loss_shift = sh, seed = seed)
    det <- colSums(s$tpm > 0); x <- s$cohort == "X"
    1 - stats::median(det[x]) / stats::median(det[!x])
  }
  bisect(loss, target, -10, 1)
}

make_percell_case <- function(fit, study, P, beta, gamma, loss_shift = -Inf, n_donor = 6, n_cell = 30,
                              seed, n_sets = 1000) {
  study <- match.arg(study, PERCELL_STUDIES)
  pool <- fit$pool
  if (study %in% c("null", "loss_null")) beta <- 0
  n_sw <- round(gamma * P)
  if (beta > 0 && n_sw == 0) stop("make_percell_case: switch subset of 0 genes (gamma * P rounds to 0)")
  if (beta > 0 && beta * n_sets * n_sw > 0.1 * length(pool))
    n_sets <- floor(0.1 * length(pool) / (beta * n_sw))                # switching genes <= 10% of the pool
  n_alt <- round(beta * n_sets)
  out <- with_seed(seed, {
    alt_genes <- sample(pool, n_alt * n_sw)
    rest <- setdiff(pool, alt_genes)
    alt_by_set <- split(alt_genes, rep(seq_len(n_alt), each = n_sw))
    sets <- c(lapply(alt_by_set, function(a) c(a, sample(rest, P - n_sw))),
              lapply(seq_len(n_sets - n_alt), function(i) sample(rest, P)))
    names(sets) <- sprintf("set%04d", seq_along(sets))
    altered <- names(sets)[seq_len(n_alt)]
    direction <- setNames(rep(c(1, -1), c(ceiling(n_alt / 2), floor(n_alt / 2))), altered)
    sw <- NULL
    if (n_alt) {
      g <- unlist(alt_by_set, use.names = FALSE)
      sw <- list(genes = g, dir = setNames(rep(direction, each = n_sw), g))
    }
    sh <- if (study %in% c("loss_null", "switch_loss")) loss_shift else -Inf
    sim <- simulate_percell(fit, n_donor, n_cell, sw, sh, seed = seed + 1e6)
    c(sim, list(counts = sim$tpm, sets = sets, altered = altered, direction = direction, n_sets = length(sets)))
  })
  out
}

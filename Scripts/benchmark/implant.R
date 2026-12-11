# Benchmark: implant known changes into real counts.
#
# Cells of one type are split at random into cohorts X and Y within each
# donor, so there is no true difference before implanting. Changes use
# binomial thinning, so counts stay counts.
#
#   null     no change
#   depth    every gene in X kept with probability 0.5
#   uniform  altered genes in all X cells, probability 2^-lfc
#   cells    altered genes in 25% of the X cells of each donor, probability 2^-(3 * lfc)
#   both     half of the altered genes thinned in X, half in Y, probability 2^-lfc

SCENARIOS <- c("null", "depth", "uniform", "cells", "both")

thin <- function(m, prob) {
  out <- stats::rbinom(length(m), as.vector(m), prob)
  matrix(as.integer(out), nrow(m), dimnames = dimnames(m))
}

make_case <- function(counts, donor, scenario, lfc, set_size, seed, n_sets = 100, n_alt = 10) {
  scenario <- match.arg(scenario, SCENARIOS)
  storage.mode(counts) <- "integer"
  cells <- colnames(counts)
  donor <- donor[cells]
  with_seed(seed, {
    # Cohorts within donors.
    is_x <- setNames(logical(length(cells)), cells)
    for (d in sort(unique(donor))) {
      i <- cells[donor == d]
      is_x[sample(i, floor(length(i) / 2))] <- TRUE
    }
    cohort <- setNames(factor(ifelse(is_x, "X", "Y"), levels = c("Y", "X")), cells)

    # Gene sets: altered sets are disjoint; the other sets avoid their genes.
    pool <- rownames(counts)[rowMeans(counts > 0) >= 0.1]
    if (length(pool) < (n_alt + 1) * set_size)
      stop("make_case: only ", length(pool), " genes are detected in at least 10% of cells")
    alt_genes <- sample(pool, n_alt * set_size)
    alt_sets <- split(alt_genes, rep(seq_len(n_alt), each = set_size))
    rest <- setdiff(pool, alt_genes)
    null_sets <- lapply(seq_len(n_sets - n_alt), function(i) sample(rest, set_size))
    sets <- c(unname(alt_sets), null_sets)
    names(sets) <- sprintf("set%03d", seq_along(sets))
    altered <- if (scenario %in% c("null", "depth")) character(0) else names(sets)[seq_len(n_alt)]

    x <- cells[is_x]; y <- cells[!is_x]
    # One subset of X cells, the same for every altered set.
    hit <- unlist(lapply(sort(unique(donor[x])), function(d) {
      xd <- x[donor[x] == d]
      sample(xd, round(0.25 * length(xd)))
    }))
    if (scenario == "depth") counts[, x] <- thin(counts[, x, drop = FALSE], 0.5)
    for (s in altered) {
      g <- sets[[s]]
      if (scenario == "uniform") counts[g, x] <- thin(counts[g, x, drop = FALSE], 2^-lfc)
      if (scenario == "cells") counts[g, hit] <- thin(counts[g, hit, drop = FALSE], 2^-(3 * lfc))
      if (scenario == "both") {
        h <- sample(g, floor(length(g) / 2))
        counts[h, x] <- thin(counts[h, x, drop = FALSE], 2^-lfc)
        k <- setdiff(g, h)
        counts[k, y] <- thin(counts[k, y, drop = FALSE], 2^-lfc)
      }
    }
    list(counts = counts, donor = donor, cohort = cohort, sets = sets, altered = altered)
  })
}

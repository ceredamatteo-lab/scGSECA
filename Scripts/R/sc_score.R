# scGSECA - class counts and association score (AS)
#
# For a gene set, each class is tested between the two cohorts with the
# likelihood-ratio (G) form of the 2x2 test: gene-cell pairs in this class
# vs in the other five classes, cohort X vs cohort Y. The six log p-values
# are combined with Fisher's method into log AS. AS ranks gene sets; it is
# not a p-value (significance comes from permutation in sc_gseca.R).

# Membership matrix: genes x sets (0/1), genes in matrix order.
set_membership <- function(genes, sets) {
  S <- matrix(0, length(genes), length(sets), dimnames = list(genes, names(sets)))
  for (j in seq_along(sets)) S[intersect(sets[[j]], genes), j] <- 1
  S
}

# List of six sets x cells matrices: gene-cell pairs of each set in each class.
set_class_counts <- function(classes, sets) {
  S <- set_membership(rownames(classes), sets)
  lapply(seq_along(CLASS_NAMES), function(k) {
    m <- crossprod(S, (classes == k) * 1)
    dimnames(m) <- list(names(sets), colnames(classes))
    m
  })
}

# x, y: n x 6 count matrices (cohort X, cohort Y). Returns log AS per row.
association_score <- function(x, y) {
  x <- matrix(x, ncol = 6); y <- matrix(y, ncol = 6)
  nx <- rowSums(x); ny <- rowSums(y); n <- nx + ny
  glog <- function(o, e) ifelse(o > 0, o * log(o / e), 0)
  logp <- numeric(nrow(x))
  for (k in 1:6) {
    a <- x[, k]; b <- nx - a; c <- y[, k]; d <- ny - c
    r <- a + c
    ea <- nx * r / n; eb <- nx * (n - r) / n; ec <- ny * r / n; ed <- ny * (n - r) / n
    g <- 2 * (glog(a, ea) + glog(b, eb) + glog(c, ec) + glog(d, ed))
    g[!is.finite(g) | n == 0] <- 0
    logp <- logp + stats::pchisq(pmax(g, 0), 1, lower.tail = FALSE, log.p = TRUE)
  }
  stats::pchisq(-2 * logp, 12, lower.tail = FALSE, log.p = TRUE)
}

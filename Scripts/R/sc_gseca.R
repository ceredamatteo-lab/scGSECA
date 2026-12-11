# scGSECA - gene set enrichment class analysis between two cohorts of cells
#
# AS ranks gene sets. Significance comes from two permutations, and the
# larger p-value is reported:
#   p_label: cohort labels shuffled among cells of the same donor;
#   p_set:   random gene sets matched for size and detection rate, which keeps
#            a general difference between the cohorts (for example depth)
#            from marking every gene set as altered.
# Requires sc_classes.R and sc_score.R.

# n_perm x sum(need) matrix of gene indices: each row draws need[b] distinct genes
# from bin b. Drawn with replacement in one call per bin, then rows with a
# repeated gene are redrawn, so every row is a draw without replacement.
draw_matched <- function(by_bin, need, n_perm) {
  need <- need[need > 0]
  do.call(cbind, lapply(names(need), function(b) {
    pool <- by_bin[[b]]; k <- need[[b]]; n <- length(pool)
    if (k == n) return(matrix(rep(pool, each = n_perm), n_perm))
    m <- matrix(sample.int(n, n_perm * k, replace = TRUE), n_perm)
    if (k > 1) {
      key <- sort(as.vector(m) + (as.vector(row(m)) - 1) * n)   # values offset by row
      bad <- unique((key[-1][key[-1] == key[-length(key)]] - 1) %/% n + 1)
      for (i in bad) m[i, ] <- sample.int(n, k)
    }
    matrix(pool[m], n_perm)
  }))
}

scgseca <- function(classes, cohort, sets, donor = NULL,
                    n_perm = max(1000, 20 * length(sets)), min_size = 10, seed = 1,
                    chunk = 250) {
  classes <- as.matrix(classes)
  cells <- sort(colnames(classes))
  classes <- classes[, cells, drop = FALSE]

  # Labels, matched by name.
  miss <- setdiff(cells, names(cohort))
  if (length(miss)) stop("scgseca: cells without a cohort label: ", paste(head(miss, 10), collapse = ", "))
  na <- cells[is.na(cohort[cells])]
  if (length(na)) stop("scgseca: cells with a missing (NA) cohort label: ", paste(head(na, 10), collapse = ", "))
  if (!is.factor(cohort))
    stop("scgseca: give cohort as a factor; its second level is X, the first Y (shift and delta are X minus Y)")
  cohort <- droplevels(cohort[cells])
  if (nlevels(cohort) != 2) stop("scgseca: the cohort labels must have exactly two levels")
  is_x <- cohort == levels(cohort)[2]

  if (is.null(donor)) {
    scope <- "single sample"
    block <- setNames(rep("all", length(cells)), cells)
  } else {
    scope <- "donors"
    miss <- setdiff(cells, names(donor))
    if (length(miss)) stop("scgseca: cells without a donor: ", paste(head(miss, 10), collapse = ", "))
    block <- setNames(as.character(donor[cells]), cells)
    na <- cells[is.na(block)]
    if (length(na)) stop("scgseca: cells with a missing (NA) donor: ", paste(head(na, 10), collapse = ", "))
    both <- tapply(is_x, block, function(z) any(z) && any(!z))
    one_sided <- names(both)[!both]
    if (length(one_sided) == length(both))
      stop("scgseca: no donor has cells in both cohorts. scGSECA compares cohorts of cells ",
           "from the same donors in both cohorts; a comparison between groups of donors is not supported.")
    if (length(one_sided)) {
      message("scgseca: donors with cells in one cohort only were left out: ", paste(one_sided, collapse = ", "))
      keep <- !block %in% one_sided
      classes <- classes[, keep, drop = FALSE]; is_x <- is_x[keep]; block <- block[keep]; cells <- cells[keep]
    }
  }
  donors <- sort(unique(block))

  # Gene sets present in the matrix.
  if (is.null(names(sets)) || anyNA(names(sets)) || any(names(sets) == "") || anyDuplicated(names(sets)))
    stop("scgseca: sets must be a named list with one unique name per gene set")
  sets <- lapply(sets, function(s) intersect(unique(s), rownames(classes)))
  if (all(lengths(sets) == 0))
    stop("scgseca: no gene set overlaps the matrix; gene identifiers in the sets must match the matrix row names")
  small <- lengths(sets) < min_size
  if (any(small)) message(sprintf("scgseca: %d gene sets with fewer than %d genes in the matrix were left out", sum(small), min_size))
  sets <- sets[!small]
  if (length(sets) == 0) stop("scgseca: no gene set has at least ", min_size, " genes in the matrix")
  if (length(sets) / (n_perm + 1) > 0.05)
    warning(sprintf(paste0("scgseca: with %d gene sets and n_perm = %d, a single altered set cannot reach FDR 0.05; ",
                           "use n_perm >= %d"), length(sets), n_perm, ceiling(20 * length(sets))))

  cc <- set_class_counts(classes, sets)                     # six sets x cells matrices
  tot <- sapply(cc, rowSums)                                # sets x 6
  count_x <- function(lab) sapply(cc, function(m) m %*% lab)
  x_obs <- matrix(count_x(as.numeric(is_x)), ncol = 6)
  y_obs <- tot - x_obs
  obs <- association_score(x_obs, y_obs)
  ns <- length(sets)

  res <- with_seed(seed, {
    # Label permutation within donors, drawn one permutation at a time (the same
    # draws whatever the chunk) and scored in chunks of `chunk` permutations so
    # that memory stays bounded with many sets and permutations.
    by_donor <- lapply(donors, function(d) which(block == d))
    hits <- numeric(ns)
    for (start in seq(1, n_perm, by = chunk)) {
      nc <- min(chunk, n_perm - start + 1)
      L <- matrix(0, length(cells), nc)
      for (j in seq_len(nc)) for (i in by_donor) L[i, j] <- sample(is_x[i])
      xp <- sapply(cc, function(m) as.vector(m %*% L))      # (sets * nc) x 6
      if (!is.matrix(xp)) xp <- matrix(xp, ncol = 6)
      yp <- tot[rep(seq_len(ns), nc), , drop = FALSE] - xp
      perm <- matrix(association_score(xp, yp), ns)
      hits <- hits + rowSums(perm <= obs)
    }
    p_label <- (1 + hits) / (n_perm + 1)

    # Random gene sets matched for size and detection rate.
    gx <- sapply(seq_along(CLASS_NAMES), function(k) rowSums(classes[, is_x, drop = FALSE] == k))
    gy <- sapply(seq_along(CLASS_NAMES), function(k) rowSums(classes[, !is_x, drop = FALSE] == k))
    detect <- rowSums(classes > 0)
    bin <- cut(rank(detect, ties.method = "first"), 10, labels = FALSE)
    names(bin) <- rownames(classes)
    by_bin <- split(seq_along(bin), bin)
    p_set <- vapply(seq_len(ns), function(s) {
      need <- table(factor(bin[sets[[s]]], levels = names(by_bin)))
      idx <- draw_matched(by_bin, need, n_perm)
      grp <- rep(seq_len(n_perm), ncol(idx))                  # as.vector(idx) runs down rows first
      xs <- rowsum(gx[as.vector(idx), , drop = FALSE], grp)
      ys <- rowsum(gy[as.vector(idx), , drop = FALSE], grp)
      (1 + sum(association_score(xs, ys) <= obs[s])) / (n_perm + 1)
    }, numeric(1))
    list(p_label = p_label, p_set = p_set)
  })

  share <- function(m) m / pmax(rowSums(m), 1)
  delta <- share(x_obs) - share(y_obs)
  colnames(delta) <- paste0("delta_", CLASS_NAMES)
  agree <- sapply(seq_along(CLASS_NAMES), function(k) {
    s <- vapply(donors, function(d) {
      i <- block == d
      dx <- share(matrix(count_x(as.numeric(is_x & i)), ncol = 6))
      dy <- share(matrix(count_x(as.numeric(!is_x & i)), ncol = 6))
      sign(dx[, k] - dy[, k]) == sign(delta[, k]) & delta[, k] != 0
    }, logical(ns))
    rowSums(matrix(s, ns))
  })
  colnames(agree) <- paste0("agree_", CLASS_NAMES)

  # Mean class (0 = not expressed counted) of the set's gene-cell pairs, X minus Y.
  w <- seq_along(CLASS_NAMES)
  shift <- as.vector(x_obs %*% w) / (lengths(sets) * sum(is_x)) -
           as.vector(y_obs %*% w) / (lengths(sets) * sum(!is_x))

  p <- pmax(res$p_label, res$p_set)
  out <- data.frame(set = names(sets), n_genes = lengths(sets), logAS = obs,
                    p_label = res$p_label, p_set = res$p_set, p = p,
                    fdr = stats::p.adjust(p, "BH"), n_donors = length(donors), shift = shift,
                    delta, agree, row.names = NULL, check.names = FALSE)
  attr(out, "scope") <- scope
  attr(out, "n_perm") <- n_perm
  out
}

# Benchmark: compared methods behind one call.
#
# Each method is f(case, lengths) and returns one p-value per gene set, named
# by set. `case` comes from make_case(); `lengths` is exonic length by gene.
#
# UCell and AUCell are reimplemented from their published definitions because
# Bioconductor is not reachable from the benchmark environment:
#   UCell  - Mann-Whitney U on per-cell ranks (ties averaged), ranks capped at 1500;
#   AUCell - area under the recovery curve over the top 5% of ranks (random ties).
# Both scores are linear in per-gene contributions, so a set score is the mean
# of its genes' contributions. Their cohort statistic is the X-Y difference of
# mean scores summed over donors, tested two-sided by shuffling labels within
# donors; the *_set variants also take the larger of that and a random-set
# p-value, so their null matches scGSECA's.

# Same permutation count as scgseca() uses by default, so every method has the same FDR floor.
n_perm_for <- function(n_sets) max(1000, 20 * n_sets)

to_tpm <- function(counts, lengths) {
  r <- counts / lengths[rownames(counts)]
  t(t(r) / colSums(r)) * 1e6
}

# Cells in name order, so results do not depend on input order.
sorted_case <- function(case) {
  o <- sort(colnames(case$counts))
  case$counts <- case$counts[, o, drop = FALSE]
  case$donor <- case$donor[o]; case$cohort <- case$cohort[o]
  case
}

quantile_classes <- function(tpm) {
  out <- apply(tpm, 2, function(v) {
    k <- integer(length(v)); e <- v > 0
    pos <- (rank(v[e], ties.method = "average") - 0.5) / sum(e)
    k[e] <- findInterval(pos, c(0, .16, .32, .48, .64, .80, 1), rightmost.closed = TRUE)
    k
  })
  dimnames(out) <- dimnames(tpm); storage.mode(out) <- "integer"
  out
}

run_scgseca <- function(case, classes) {
  r <- scgseca(classes, case$cohort, case$sets, case$donor)
  p <- setNames(r$p, r$set)[names(case$sets)]
  attr(p, "result") <- r   # full table, used for the direction of change
  p
}

# Per-gene contributions to a set score (genes x cells); a set score is the column
# mean over its genes, up to a constant that cancels in X-Y differences.
ucell_contrib <- function(tpm, max_rank = 1500) {
  r <- apply(-tpm, 2, rank, ties.method = "average")
  -pmin(r, max_rank + 1) / max_rank
}
aucell_contrib <- function(tpm, top = 0.05) {
  m <- ceiling(top * nrow(tpm))
  r <- with_seed(1L, apply(-tpm, 2, rank, ties.method = "random"))
  pmax(m - r + 1, 0) / m
}

# Within-donor label permutations as weights: column p gives, for each cell,
# 1/n_x(d) if labelled X and -1/n_y(d) if labelled Y, so S %*% W is the sum over
# donors of mean(X) - mean(Y).
perm_weights <- function(is_x, block, n_perm) {
  W <- matrix(0, length(is_x), n_perm + 1)
  for (d in sort(unique(block))) {
    i <- which(block == d); nx <- sum(is_x[i]); ny <- length(i) - nx
    lab <- cbind(is_x[i], with_seed(1L, replicate(n_perm, sample(is_x[i]))))
    W[i, ] <- ifelse(lab, 1 / nx, -1 / ny)
  }
  W   # column 1 = observed labels
}

score_test <- function(case, contrib, with_sets, n_perm = n_perm_for(length(case$sets))) {
  is_x <- case$cohort == "X"
  genes <- rownames(contrib)
  sets <- lapply(case$sets, intersect, genes)
  S <- t(set_membership(genes, sets)) / lengths(sets)          # sets x genes, row means
  W <- perm_weights(is_x, as.character(case$donor), n_perm)
  stat <- (S %*% contrib) %*% W                                  # sets x (n_perm + 1)
  p_label <- (1 + rowSums(abs(stat[, -1, drop = FALSE]) >= abs(stat[, 1]) - 1e-12)) / (n_perm + 1)
  if (!with_sets) return(setNames(p_label, names(sets)))
  gstat <- as.vector(contrib %*% W[, 1])                          # gene-level statistic
  detect <- rowSums(case$counts[genes, , drop = FALSE] > 0)
  bin <- cut(rank(detect, ties.method = "first"), 10, labels = FALSE)
  by_bin <- split(seq_along(bin), bin)
  p_set <- with_seed(2L, vapply(seq_along(sets), function(s) {
    need <- table(factor(bin[match(sets[[s]], genes)], levels = names(by_bin)))
    rnd <- rowSums(matrix(gstat[draw_matched(by_bin, need, n_perm)], n_perm)) / length(sets[[s]])
    (1 + sum(abs(rnd) >= abs(stat[s, 1]) - 1e-12)) / (n_perm + 1)
  }, numeric(1)))
  setNames(pmax(p_label, p_set), names(sets))
}

fry_mixed <- function(case) {
  grp <- paste(case$donor, case$cohort, sep = "|")
  u <- sort(unique(grp))
  pb <- sapply(u, function(g) rowSums(case$counts[, grp == g, drop = FALSE]))
  logcpm <- log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
  donor <- factor(sub("\\|.*", "", u)); cohort <- factor(sub(".*\\|", "", u), levels = c("Y", "X"))
  design <- stats::model.matrix(~ donor + cohort)
  idx <- lapply(case$sets, function(s) which(rownames(logcpm) %in% s))
  r <- limma::fry(logcpm, index = idx, design = design, contrast = ncol(design), sort = "none")
  setNames(r$PValue.Mixed, rownames(r))[names(case$sets)]
}

METHODS <- list(
  scgseca = function(case, lengths) {
    case <- sorted_case(case); tpm <- to_tpm(case$counts, lengths)
    run_scgseca(case, assign_classes(tpm, cores = 2))
  },
  scgseca_quantile = function(case, lengths) {
    case <- sorted_case(case); tpm <- to_tpm(case$counts, lengths)
    run_scgseca(case, quantile_classes(tpm))
  },
  ucell = function(case, lengths) {
    case <- sorted_case(case); score_test(case, ucell_contrib(to_tpm(case$counts, lengths)), FALSE)
  },
  aucell = function(case, lengths) {
    case <- sorted_case(case); score_test(case, aucell_contrib(to_tpm(case$counts, lengths)), FALSE)
  },
  ucell_set = function(case, lengths) {
    case <- sorted_case(case); score_test(case, ucell_contrib(to_tpm(case$counts, lengths)), TRUE)
  },
  aucell_set = function(case, lengths) {
    case <- sorted_case(case); score_test(case, aucell_contrib(to_tpm(case$counts, lengths)), TRUE)
  },
  fry_mixed = function(case, lengths) fry_mixed(sorted_case(case))
)

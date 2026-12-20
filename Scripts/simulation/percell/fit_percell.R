# Per-cell study (spec 2026-12-20): fits on real cells that feed the simulator.
#   cells  one row per real cell: donor, type, NE fraction nu, unimodal/bimodal call and mixture
#          parameters on the log2 TPM scale (bimodal: mu1 s1 mu2 s2 lambda; all: mu s of expressed values)
#   q, n   type x gene: share of the type's bimodal cells expressing the gene in which it is HE, and share of the
#          type's cells in which it is NE, each with a 0.5 pseudo-count
#   pool   genes with TPM >= 1 in >= 10 % of cells; ref_mu1 median mu1 of bimodal cells

fit_percell <- function(tpm, donor, type, cores = 1, nboot = 10, seed = 1) {
  cells <- colnames(tpm)
  pool <- rownames(tpm)[rowMeans(tpm >= NE_TPM) >= 0.1]
  tpm <- tpm[pool, , drop = FALSE]
  fits <- parallel::mclapply(cells, function(cl) fit_cell(tpm[, cl], nboot, seed), mc.cores = cores)
  tab <- do.call(rbind, lapply(fits, as.data.frame))
  tab <- cbind(data.frame(cell = cells, donor = unname(donor[cells]), type = unname(type[cells])), tab)
  ref_mu1 <- if (any(tab$bimodal)) stats::median(tab$mu1[tab$bimodal]) else stats::median(tab$mu, na.rm = TRUE)
  k <- classes_mixture(tpm, ref_mu1, cores, nboot, seed)
  types <- sort(unique(tab$type))
  q <- t(sapply(types, function(t) {
    b <- tab$cell[tab$type == t & tab$bimodal]
    (rowSums(k[, b, drop = FALSE] >= 3L) + 0.5) / (rowSums(k[, b, drop = FALSE] > 0L) + 1)   # among expressed
  }))
  n <- t(sapply(types, function(t) {
    a <- tab$cell[tab$type == t]
    (rowSums(k[, a, drop = FALSE] == 0L) + 0.5) / (length(a) + 1)
  }))
  dimnames(q) <- dimnames(n) <- list(types, pool)
  list(cells = tab, q = q, n = n, pool = pool, ref_mu1 = ref_mu1)
}

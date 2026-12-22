# Per-cell study (spec 2026-12-20): fits on real cells that feed the simulator.
#   cells  one row per real cell: donor, type, NE fraction nu, unimodal/bimodal call and mixture
#          parameters on the log2 TPM scale (bimodal: mu1 s1 mu2 s2 lambda; all: mu s of expressed values)
#   q, n   type x gene: mean posterior of the high component over the type's bimodal cells expressing the gene, and share of the
#          type's cells in which it is NE, each with a 0.5 pseudo-count
#          and generating parameters g_mu1 g_s1 g_mu2 g_s2 (gen_params) for bimodal cells
#   pool   genes with TPM >= 1 in >= 10 % of cells; ref_mu1 median mu1 of bimodal cells

fit_percell <- function(tpm, donor, type, cores = 1, nboot = 10, seed = 1) {
  cells <- colnames(tpm)
  pool <- rownames(tpm)[rowMeans(tpm >= NE_TPM) >= 0.1]
  tpm <- tpm[pool, , drop = FALSE]
  fits <- parallel::mclapply(cells, function(cl) { m <- mixture_cell(tpm[, cl], nboot, seed); m$post <- NULL; m },
                             mc.cores = cores)
  names(fits) <- cells
  tab <- do.call(rbind, lapply(fits, function(m) as.data.frame(m$par)))
  tab <- cbind(data.frame(cell = cells, donor = unname(donor[cells]), type = unname(type[cells])), tab)
  rownames(tab) <- NULL
  gen <- parallel::mclapply(seq_len(nrow(tab)), function(i) {
    p <- as.list(tab[i, ])
    if (!isTRUE(p$bimodal)) return(list(g_mu1 = NA_real_, g_s1 = NA_real_, g_mu2 = NA_real_, g_s2 = NA_real_))
    gen_params(p, n = max(round((1 - p$nu) * length(pool)), 50), seed = seed + i)
  }, mc.cores = cores)
  tab <- cbind(tab, do.call(rbind, lapply(gen, as.data.frame)))
  ref_mu1 <- if (any(tab$bimodal)) stats::median(tab$mu1[tab$bimodal]) else stats::median(tab$mu, na.rm = TRUE)
  ph <- vapply(fits, `[[`, numeric(length(pool)), "p_he"); dimnames(ph) <- list(pool, cells)
  ne <- tpm < NE_TPM
  types <- sort(unique(tab$type))
  q <- t(sapply(types, function(t) {                     # mean posterior of the high component, expressing bimodal cells
    b <- tab$cell[tab$type == t & tab$bimodal]
    (rowSums(ph[, b, drop = FALSE], na.rm = TRUE) + 0.5) / (rowSums(!is.na(ph[, b, drop = FALSE])) + 1)
  }))
  n <- t(sapply(types, function(t) {
    a <- tab$cell[tab$type == t]
    (rowSums(ne[, a, drop = FALSE]) + 0.5) / (length(a) + 1)
  }))
  dimnames(q) <- dimnames(n) <- list(types, pool)
  list(cells = tab, q = q, n = n, pool = pool, ref_mu1 = ref_mu1)
}

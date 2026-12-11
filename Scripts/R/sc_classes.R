# scGSECA - expression classes for single cells
#
# Every cell is described by a two-component Gaussian mixture on log2 of its
# expressed values (low and high expression), as bulk GSECA does for each
# sample. Genes are then assigned to six expression classes:
#   LE (1), ME (2), HE1-HE4 (3-6); not expressed = 0 and never tested.

CLASS_NAMES <- c("LE", "ME", "HE1", "HE2", "HE3", "HE4")

# Run `expr` with a fixed seed without changing the caller's random stream.
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Fit one cell. Returns NULL when no acceptable two-component fit is found.
fit_cell <- function(lv, n_starts = 10) {
  start <- unname(stats::quantile(lv, c(.25, .75)))
  fits <- with_seed(1L, lapply(seq_len(n_starts), function(i) {
    out <- NULL
    utils::capture.output(out <- tryCatch(
      mixtools::normalmixEM(lv, k = 2, mu = start, maxit = 10000, epsilon = 1e-3, fast = TRUE),
      error = function(e) NULL))
    out
  }))
  fits <- Filter(function(f) !is.null(f) && is.finite(f$loglik), fits)
  ok <- vapply(fits, function(f) {
    o <- order(f$mu)
    all(f$lambda >= 0.1) && f$mu[o[1]] + f$sigma[o[1]] < f$mu[o[2]]
  }, logical(1))
  fits <- fits[ok]
  if (length(fits) == 0) return(NULL)
  best <- fits[[which.max(vapply(fits, function(f) f$loglik, numeric(1)))]]
  o <- order(best$mu)
  list(mu = best$mu[o], posterior = best$posterior[, o, drop = FALSE])
}

# Classes for the expressed values of one cell, or NULL if the fit fails.
classes_for_cell <- function(x) {
  out <- integer(length(x))
  e <- which(x > 0)
  lv <- log2(x[e])
  f <- fit_cell(lv)
  if (is.null(f)) return(NULL)
  k <- rep(2L, length(lv))                                   # ME
  k[f$posterior[, 1] >= 0.8 | lv < f$mu[1]] <- 1L            # LE
  he <- f$posterior[, 2] >= 0.8 | lv > f$mu[2]
  if (any(he)) {
    pos <- (rank(lv[he], ties.method = "average") - 0.5) / sum(he)
    k[he] <- 3L + findInterval(pos, c(.25, .5, .75))          # HE1-HE4
  }
  out[e] <- k
  out
}

# Share of a cell's expressed values taken by its most frequent value.
tie_share <- function(x) {
  v <- x[x > 0]
  if (length(v) == 0) return(0)
  max(tabulate(match(v, unique(v)))) / length(v)
}

assign_classes <- function(tpm, max_fail = 0.1, cores = 1) {
  tpm <- as.matrix(tpm)
  if (is.null(rownames(tpm)) || is.null(colnames(tpm)))
    stop("assign_classes: the matrix needs gene names as row names and cell names as column names")
  ties <- stats::median(apply(tpm, 2, tie_share))
  if (ties > 0.05)
    stop(sprintf(paste0("assign_classes: in the median cell %.0f%% of expressed genes have the same value. ",
                        "These look like raw or UMI counts; scGSECA needs length-normalised values ",
                        "(TPM) from a full-length protocol."), 100 * ties))
  cols <- seq_len(ncol(tpm))
  res <- if (cores > 1) parallel::mclapply(cols, function(j) classes_for_cell(tpm[, j]), mc.cores = cores)
         else lapply(cols, function(j) classes_for_cell(tpm[, j]))
  fitted <- !vapply(res, is.null, logical(1))
  n_fail <- sum(!fitted)
  message(sprintf("assign_classes: %d of %d cells could not be fitted and were left out", n_fail, length(cols)))
  if (n_fail / length(cols) > max_fail)
    stop(sprintf("assign_classes: %.0f%% of cells could not be fitted (limit %.0f%%)",
                 100 * n_fail / length(cols), 100 * max_fail))
  out <- do.call(cbind, res[fitted])
  dimnames(out) <- list(rownames(tpm), colnames(tpm)[fitted])
  storage.mode(out) <- "integer"
  out
}

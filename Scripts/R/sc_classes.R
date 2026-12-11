# scGSECA - expression classes for single cells
#
# Every cell's expression profile is discretized by fixed quantile bands of its
# expressed genes (TPM > 0; ties get the average rank). Six classes:
#   LE [0, .16), ME [.16, .32), HE1 [.32, .48), HE2 [.48, .64), HE3 [.64, .80),
#   HE4 [.80, 1]; not expressed = 0 and never tested.
# The bands are fixed (design 2026-12-11) and are not tuned on data.

CLASS_NAMES <- c("LE", "ME", "HE1", "HE2", "HE3", "HE4")
CLASS_BREAKS <- c(0, .16, .32, .48, .64, .80, 1)

# Run `expr` with a fixed seed without changing the caller's random stream.
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Classes for one cell (0 = not expressed).
classes_for_cell <- function(x) {
  out <- integer(length(x))
  e <- which(x > 0)
  if (length(e) == 0) return(out)
  pos <- (rank(x[e], ties.method = "average") - 0.5) / length(e)
  out[e] <- findInterval(pos, CLASS_BREAKS, rightmost.closed = TRUE)
  out
}

# Share of a cell's expressed values taken by its most frequent value.
tie_share <- function(x) {
  v <- x[x > 0]
  if (length(v) == 0) return(0)
  max(tabulate(match(v, unique(v)))) / length(v)
}

assign_classes <- function(tpm, cores = 1) {
  tpm <- as.matrix(tpm)
  if (is.null(rownames(tpm)) || is.null(colnames(tpm)))
    stop("assign_classes: the matrix needs gene names as row names and cell names as column names")
  ties <- stats::median(apply(tpm, 2, tie_share))
  if (ties > 0.05)
    stop(sprintf(paste0("assign_classes: in the median cell %.0f%% of expressed genes have the same value. ",
                        "These look like raw or UMI counts; scGSECA needs length-normalised values ",
                        "(TPM) from a full-length protocol."), 100 * ties))
  out <- apply(tpm, 2, classes_for_cell)
  out <- matrix(out, nrow(tpm), dimnames = dimnames(tpm))
  storage.mode(out) <- "integer"
  out
}

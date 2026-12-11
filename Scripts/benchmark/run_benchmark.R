#!/usr/bin/env Rscript
# Run the scGSECA benchmark on real cells with implanted changes, or apply the go rule.
#
#   Rscript Scripts/benchmark/run_benchmark.R --seeds 1:50 --out Results/benchmark/results.csv
#   Rscript Scripts/benchmark/run_benchmark.R --decide --out Results/benchmark/results.csv
# Options: --datasets pancreas,gbm  --cells-per-donor 40  --data <dir with GEO files>  --cores 2
# Results are appended case by case, so an interrupted run resumes where it stopped.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else args[i + 1]
}
usage <- "run_benchmark.R --seeds A:B --out FILE [--datasets pancreas,gbm] [--cells-per-donor 40] [--data DIR] [--cores 2] | --decide --out FILE"
out <- opt("out")
if (is.null(out)) { message(usage); quit(save = "no", status = 1) }

for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R",
            "Scripts/benchmark/implant.R", "Scripts/benchmark/methods.R",
            "Scripts/benchmark/datasets.R", "Scripts/benchmark/decide.R")) source(f)

if ("--decide" %in% args) {
  d <- decide(utils::read.csv(out))
  print(d$table, digits = 3, row.names = FALSE)
  cat(sprintf("\ncalibrated %s | power_ok %s | direction_ok %s | GO %s\n",
              d$calibrated, d$power_ok, d$direction_ok, d$go))
  quit(save = "no", status = 0)
}

seeds <- eval(parse(text = opt("seeds", "1")))
datasets <- strsplit(opt("datasets", "pancreas,gbm"), ",")[[1]]
per_donor <- as.integer(opt("cells-per-donor", "40"))
data_dir <- opt("data", Sys.getenv("SCGSECA_BENCH_DATA", "~/data"))
cores <- as.integer(opt("cores", "2"))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)

# Classes cached per cell by content: cells untouched by implanting are fitted once.
class_cache <- new.env()
cached_classes <- function(tpm) {
  key <- vapply(seq_len(ncol(tpm)), function(j) paste(colnames(tpm)[j], digest_col(tpm[, j])), "")
  todo <- which(!vapply(key, exists, logical(1), envir = class_cache, inherits = FALSE))
  if (length(todo)) {
    res <- parallel::mclapply(todo, function(j) classes_for_cell(tpm[, j]), mc.cores = cores)
    for (i in seq_along(todo)) assign(key[todo[i]], res[[i]], envir = class_cache)
  }
  res <- mget(key, envir = class_cache)
  ok <- !vapply(res, is.null, logical(1))
  k <- do.call(cbind, res[ok]); dimnames(k) <- list(rownames(tpm), colnames(tpm)[ok])
  storage.mode(k) <- "integer"
  attr(k, "not_fitted") <- mean(!ok)
  k
}
digest_col <- function(v) { f <- tempfile(); on.exit(unlink(f)); saveRDS(v, f, compress = FALSE); unname(tools::md5sum(f)) }

grid <- rbind(expand.grid(scenario = c("null", "depth"), lfc = NA, stringsAsFactors = FALSE),
              expand.grid(scenario = ALTERATIONS, lfc = c(.25, .5, 1), stringsAsFactors = FALSE))
grid <- merge(grid, data.frame(set_size = c(25, 100)))
done <- if (file.exists(out)) unique(do.call(paste, utils::read.csv(out)[, c("dataset", "seed", "set_size", "scenario", "lfc")])) else character(0)

for (ds in datasets) {
  d <- load_dataset(ds, data_dir)
  pick <- with_seed(99L, unlist(lapply(split(names(d$donor), d$donor), function(z) sort(sample(z, min(per_donor, length(z)))))))
  counts <- d$counts[, pick]; donor <- d$donor[pick]
  counts <- counts[rowSums(counts > 0) > 0, ]
  message(sprintf("%s: %d cells from %d donors, %d genes", ds, ncol(counts), length(unique(donor)), nrow(counts)))
  for (seed in seeds) for (g in seq_len(nrow(grid))) {
    sc <- grid$scenario[g]; lfc <- grid$lfc[g]; size <- grid$set_size[g]
    if (paste(ds, seed, size, sc, lfc) %in% done) next
    t0 <- Sys.time()
    cs <- sorted_case(make_case(counts, donor, sc, if (is.na(lfc)) 0 else lfc, size, seed))
    tpm <- to_tpm(cs$counts, d$lengths)
    k <- cached_classes(tpm)
    p <- list(scgseca = run_scgseca(cs, k))
    full <- attr(p$scgseca, "result")
    p$scgseca_quantile <- run_scgseca(cs, quantile_classes(tpm))
    for (m in c("ucell", "aucell", "ucell_set", "aucell_set", "fry_mixed")) p[[m]] <- METHODS[[m]](cs, d$lengths)
    alt <- cs$altered; nul <- setdiff(names(cs$sets), alt)
    rows <- do.call(rbind, lapply(names(p), function(m) {
      pv <- p[[m]]; fdr <- stats::p.adjust(pv, "BH")
      direction <- NA_real_
      if (m == "scgseca" && sc == "uniform") {
        found <- full$set %in% alt & full$fdr <= 0.05
        if (any(found)) direction <- mean(full$delta_LE[found] > 0 & full$delta_HE4[found] < 0)
      }
      data.frame(dataset = ds, seed = seed, set_size = size, scenario = sc, lfc = lfc, method = m,
                 fpr = mean(pv[nul] <= 0.05), power = if (length(alt)) mean(fdr[alt] <= 0.05) else NA_real_,
                 direction = direction, not_fitted = if (m == "scgseca") attr(k, "not_fitted") else NA_real_,
                 seconds = NA_real_)
    }))
    rows$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    utils::write.table(rows, out, sep = ",", row.names = FALSE, col.names = !file.exists(out), append = file.exists(out))
    message(sprintf("%s seed %d %s lfc %s size %d: %.0f s", ds, seed, sc, lfc, size, rows$seconds[1]))
  }
}

#!/usr/bin/env Rscript
# Per-cell study (spec 2026-12-20): run the grid for one dataset.
#   Rscript Scripts/simulation/percell/run_percell.R --fit DIR --dataset NAME --out FILE [--cores 8] [--rows A:B] [--n-sets 1000]
# DIR holds fit_NAME.rds and loss_NAME.rds from realism_percell.R (the gate must have passed). One row per case and
# method is appended to FILE after every batch; cases already in FILE are skipped, so an interrupted run resumes.
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
known <- c("--fit", "--dataset", "--out", "--cores", "--rows", "--n-sets")
if (length(setdiff(args[startsWith(args, "--")], known)) || is.null(opt("fit")) || is.null(opt("dataset")) || is.null(opt("out"))) {
  message("run_percell.R --fit DIR --dataset NAME --out FILE [--cores 8] [--rows A:B] [--n-sets 1000]"); quit(save = "no", status = 1)
}
for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_mixture.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R",
            "Scripts/benchmark/methods.R", "Scripts/simulation/simulate.R", "Scripts/simulation/metrics.R",
            "Scripts/simulation/percell/simulate_percell.R", "Scripts/simulation/percell/methods_percell.R")) source(f)
dir <- opt("fit"); ds <- opt("dataset"); out <- opt("out")
cores <- as.integer(opt("cores", "8")); n_sets <- as.integer(opt("n-sets", "1000"))
fit <- readRDS(file.path(dir, paste0("fit_", ds, ".rds"))); loss <- readRDS(file.path(dir, paste0("loss_", ds, ".rds")))
grid <- percell_grid()
rows <- if (is.null(opt("rows"))) seq_len(nrow(grid)) else eval(parse(text = opt("rows")))
keys <- c("study", "P", "beta", "gamma", "n_donor", "n_cell", "seed")
key <- function(df) do.call(paste, c(list(ds), df[, keys]))
done <- if (file.exists(out)) { o <- utils::read.csv(out, na.strings = "NA"); unique(key(o[o$dataset == ds, ])) } else character(0)
todo <- rows[!key(grid[rows, ]) %in% done]
message(sprintf("%s: %d of %d selected cases to run (loss shift %.3f)", ds, length(todo), length(rows), loss))
run_row <- function(i) {
  g <- grid[i, ]; t0 <- Sys.time()
  cs <- sorted_case(make_percell_case(fit, g$study, g$P, g$beta, g$gamma, loss, g$n_donor, g$n_cell, g$seed, n_sets))
  p <- lapply(PERCELL_METHODS, function(f) f(cs, fit$ref_mu1))
  full <- attr(p$scgseca, "result")
  shift <- if (startsWith(g$study, "switch")) setNames(full$shift, full$set) else NULL
  r <- do.call(rbind, lapply(names(p), function(m) cbind(g, method = m, sim_metrics(p[[m]], cs, if (m == "scgseca") shift))))
  cbind(dataset = ds, r, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
for (b in split(todo, ceiling(seq_along(todo) / cores))) {
  res <- parallel::mclapply(b, run_row, mc.cores = cores)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("case(s) ", paste(b[bad], collapse = ", "), " failed: ", as.character(res[[which(bad)[1]]]))
  res <- do.call(rbind, res)
  utils::write.table(res, out, sep = ",", row.names = FALSE, col.names = !file.exists(out), append = file.exists(out))
  message(sprintf("%s: rows %s done", ds, paste(range(b), collapse = "-")))
}

#!/usr/bin/env Rscript
# Run the simulation grid for one fitted dataset (spec 2026-12-13).
#
#   Rscript Scripts/simulation/run_simulation.R --params DIR --dataset NAME --out FILE [--cores 8] [--rows A:B] [--n-sets 1000]
# DIR holds NAME.rds from fit_sim_params(); the sparsity shift is calibrated once and cached as NAME_dropshift.rds.
# One row per case and method is appended to FILE after every batch of --cores cases; cases already in FILE
# are skipped, so an interrupted run resumes.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
usage <- "run_simulation.R --params DIR --dataset NAME --out FILE [--cores 8] [--rows A:B] [--n-sets 1000]"
known <- c("--params", "--dataset", "--out", "--cores", "--rows", "--n-sets")
flags <- args[startsWith(args, "--")]
if (length(setdiff(flags, known)) || is.null(opt("params")) || is.null(opt("dataset")) || is.null(opt("out"))) {
  message(usage); quit(save = "no", status = 1)
}
for (f in c("Scripts/R/sc_classes.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R", "Scripts/benchmark/methods.R",
            "Scripts/simulation/fit.R", "Scripts/simulation/simulate.R", "Scripts/simulation/metrics.R")) source(f)

dir <- opt("params"); ds <- opt("dataset"); out <- opt("out")
cores <- as.integer(opt("cores", "8")); n_sets <- as.integer(opt("n-sets", "1000"))
params <- readRDS(file.path(dir, paste0(ds, ".rds")))
shift_file <- file.path(dir, paste0(ds, "_dropshift.rds"))
if (!file.exists(shift_file)) saveRDS(calibrate_drop_shift(params, 0.2, seed = 1), shift_file)
drop_shift <- readRDS(shift_file)

grid <- sim_grid()
rows <- if (is.null(opt("rows"))) seq_len(nrow(grid)) else eval(parse(text = opt("rows")))
keys <- c("study", "P", "beta", "gamma", "fc", "Ds", "fcd", "n_donor", "n_cell", "seed")
key <- function(df) do.call(paste, c(list(ds), df[, keys]))
done <- if (file.exists(out)) unique(key(utils::read.csv(out)[utils::read.csv(out)$dataset == ds, ])) else character(0)
todo <- rows[!key(grid[rows, ]) %in% done]
message(sprintf("%s: %d of %d selected cases to run (dropout logit shift %.3f)", ds, length(todo), length(rows), drop_shift))

run_row <- function(i) {
  g <- grid[i, ]; t0 <- Sys.time()
  cs <- sorted_case(make_sim_case(params, g$study, g$P, g$beta, g$gamma, g$fc, g$Ds, g$fcd, drop_shift,
                                  g$n_donor, g$n_cell, g$seed, n_sets))
  tpm <- to_tpm(cs$counts, params$lengths)
  p <- list(scgseca = run_scgseca(cs, assign_classes(tpm)))
  full <- attr(p$scgseca, "result")
  for (m in c("ucell_set", "aucell_set", "fry_mixed")) p[[m]] <- METHODS[[m]](cs, params$lengths)
  shift <- if (startsWith(g$study, "fc")) setNames(full$shift, full$set) else NULL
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

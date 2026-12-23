#!/usr/bin/env Rscript
# Per-cell study (spec 2026-12-20): summary with the pre-stated verdict.
#   Rscript Scripts/simulation/percell/summarize_percell.R <results.csv> <realism.csv> <summary.md>
args <- commandArgs(trailingOnly = TRUE)
source("Scripts/simulation/metrics.R")
r <- utils::read.csv(args[1], na.strings = "NA"); real <- utils::read.csv(args[2])
r$f1[is.na(r$f1) & !is.na(r$power) & r$power == 0] <- 0
pass <- tapply(real$pass, real$dataset, all)
v <- percell_verdict(r, pass)
md <- function(df) paste(c(paste("|", paste(names(df), collapse = " | "), "|"), paste(rep("|---", ncol(df)), collapse = ""),
                           apply(df, 1, function(z) paste("|", paste(trimws(z), collapse = " | "), "|"))), collapse = "\n")
nul <- stats::aggregate(fpr ~ dataset + study + method, r[r$study %in% c("null", "loss_null"), ], mean)
pw <- stats::aggregate(cbind(power, f1) ~ dataset + study + gamma + method, r[startsWith(r$study, "switch"), ], mean)
dir <- stats::aggregate(direction ~ dataset + study, r[r$method == "scgseca" & startsWith(r$study, "switch"), ], mean)
prs <- do.call(rbind, lapply(names(pass)[pass], function(d) cbind(dataset = d, paired_by_seed(r[r$dataset == d, ]))))
prs$mean <- round(prs$mean, 4); prs$se <- round(prs$se, 4)
lines <- c("# scGSECA per-cell bimodal study — summary", "",
  sprintf("Rows: %d; datasets: %s; realism gate passed: %s.", nrow(r), paste(sort(unique(r$dataset)), collapse = ", "),
          paste(names(pass)[pass], collapse = ", ")), "", "## Pre-stated verdict", "",
  sprintf("1. Calibration (scGSECA type I error <= 0.075 in every null and loss-null grid cell): **%s**.",
          if (v$calibrated) "holds" else "does not hold"),
  sprintf("2. Power advantage (switch study, margin over max(UCell, AUCell) >= 0.10 in every passing dataset, at least two): **%s** (margins: %s).",
          if (v$advantage) "may be claimed" else "may not be claimed", paste(sprintf("%s %+.3f", names(v$margins), v$margins), collapse = ", ")),
  "", "## Type I error", "", md(nul), "", "## Power and F1 by switching share gamma", "", md(pw), "",
  "## scGSECA minus UCell power, paired by case (SE over seeds)", "", md(prs), "",
  "## Direction (scGSECA)", "", md(dir))
writeLines(lines, args[3])
cat(sprintf("calibrated %s | advantage %s\n", v$calibrated, v$advantage))

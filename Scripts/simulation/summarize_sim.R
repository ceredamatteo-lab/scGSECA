#!/usr/bin/env Rscript
# Summarise the simulation run and apply the spec's pre-stated reading (spec 2026-12-13).
#   Rscript Scripts/simulation/summarize_sim.R Results/simulation/results.csv Results/simulation/summary.md
# 1. Calibration: every null and sparsity-null grid cell (dataset x P x size) has mean scGSECA fpr <= 0.075.
# 2. Heterogeneity claim: dispersion study (unconfounded), mean power of scGSECA minus max(ucell_set,
#    aucell_set) >= 0.10, averaged over the grid, in every dataset.
# 3. Fold-change power, F1 and direction are reported as they come.
args <- commandArgs(trailingOnly = TRUE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "metrics.R"))
r <- fill_f1(utils::read.csv(args[1])); out <- args[2]
fmt <- function(x) ifelse(is.na(x), "–", sprintf("%.3f", x))
md <- function(df) paste(c(paste("|", paste(names(df), collapse = " | "), "|"), paste(rep("|---", ncol(df)), collapse = ""),
                           apply(df, 1, function(z) paste("|", paste(z, collapse = " | "), "|"))), collapse = "\n")

nul <- r[r$study %in% c("null", "sparsity_null"), ]
cal <- stats::aggregate(fpr ~ dataset + study + P + n_donor + n_cell + method, nul, mean)
sc <- cal[cal$method == "scgseca", ]
over <- sc[sc$fpr > 0.075, ]
calibrated <- nrow(over) == 0

dis <- r[r$study == "dispersion", ]
pw <- stats::aggregate(power ~ dataset + method, dis, mean)
w <- stats::reshape(pw, idvar = "dataset", timevar = "method", direction = "wide")
margin <- w$power.scgseca - pmax(w$power.ucell_set, w$power.aucell_set)
hetero <- all(margin >= 0.10)

fc <- stats::aggregate(cbind(power, f1) ~ dataset + study + fc + method, r[r$study %in% c("fc", "fc_confounded") & r$n_donor == 6, ], mean)
dir <- stats::aggregate(direction ~ dataset + study, r[r$method == "scgseca" & r$study %in% c("fc", "fc_confounded"), ], mean)
dsg <- stats::aggregate(cbind(power, f1) ~ dataset + study + Ds + fcd + method, r[startsWith(r$study, "dispersion"), ], mean)
fpr_tab <- stats::aggregate(fpr ~ dataset + study + method, nul, mean)

lines <- c("# scGSECA simulation benchmark — summary", "",
  sprintf("Cases: %d rows, %d datasets, methods: %s.", nrow(r), length(unique(r$dataset)), paste(sort(unique(r$method)), collapse = ", ")), "",
  "## Pre-stated reading", "",
  sprintf("1. Calibration (scGSECA type I error ≤ 0.075 in every null and sparsity-null grid cell): **%s**%s",
          if (calibrated) "holds" else "does not hold",
          if (calibrated) "." else sprintf("; %d of %d grid cells above (listed below).", nrow(over), nrow(sc))),
  sprintf("2. Heterogeneity claim (dispersion power margin over max(UCell, AUCell) ≥ 0.10 in every dataset): **%s** (margins: %s).",
          if (hetero) "may be claimed" else "may not be claimed", paste(sprintf("%s %+.3f", w$dataset, margin), collapse = ", ")),
  "3. Fold-change power, F1 and direction: reported below, no claim of superiority unless rule 2's margin is met there.", "",
  "## Type I error (p ≤ 0.05 among unaltered sets), mean over grid cells", "",
  md(transform(stats::reshape(fpr_tab, idvar = c("dataset", "study"), timevar = "method", direction = "wide"),
               row.names = NULL)), "")
if (!calibrated) lines <- c(lines, "### Null grid cells above 0.075 (scGSECA)", "", md(over), "")
lines <- c(lines, "## Dispersion study, power and F1 by D_s and fc_d", "", md(dsg), "",
           "## Fold-change study (main grid), power and F1", "", md(fc), "",
           "## Direction (scGSECA, share of called altered sets with the right sign)", "", md(dir), "")
writeLines(lines, out)
cat(sprintf("calibrated %s | heterogeneity claim %s\n", calibrated, hetero))

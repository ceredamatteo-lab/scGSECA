# Write Results/benchmark/summary.md from the benchmark results.
#   Rscript Scripts/benchmark/summarize.R Results/benchmark/results.csv Results/benchmark/summary.md
args <- commandArgs(trailingOnly = TRUE)
inp <- if (length(args) >= 1) args[1] else "Results/benchmark/results.csv"
outp <- if (length(args) >= 2) args[2] else "Results/benchmark/summary.md"
source("Scripts/benchmark/decide.R")

r <- utils::read.csv(inp)
d <- decide(r)
fmt <- function(x, pct = TRUE) ifelse(is.na(x), "–", if (pct) sprintf("%.1f%%", 100 * x) else sprintf("%.2f", x))
md_table <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(z) paste0("| ", paste(z, collapse = " | "), " |")))
}
yn <- function(x) if (isTRUE(x)) "yes" else "no"

lines <- c("# scGSECA go/no-go benchmark",
  "",
  sprintf("Results from `%s`: %d seeds per dataset; datasets %s.", inp,
          length(unique(r$seed)), paste(unique(r$dataset), collapse = ", ")),
  "",
  "## Decision",
  "",
  sprintf("- Calibrated (FPR ≤ 7.5%% in null and depth, both datasets): **%s**", yn(d$calibrated)),
  sprintf("- Power (≥ best of ucell_set / aucell_set − 0.10, both datasets): **%s**", yn(d$power_ok)),
  sprintf("- Direction (≥ 0.9 of found uniform sets have LE up and HE4 down): **%s**", yn(d$direction_ok)),
  sprintf("- **GO: %s**", yn(d$go)),
  "")
tab <- d$table
num <- vapply(tab, is.numeric, logical(1))
tab[num] <- lapply(tab[num], function(x) fmt(x))
lines <- c(lines, md_table(tab), "")

# FPR per method and scenario (null sets in every case)
lines <- c(lines, "## False positive rate (FDR < 0.05 among unaltered sets)", "")
f <- aggregate(fpr ~ dataset + method + scenario, r, mean)
fw <- reshape(f, idvar = c("dataset", "method"), timevar = "scenario", direction = "wide")
names(fw) <- sub("^fpr\\.", "", names(fw))
fw[-(1:2)] <- lapply(fw[-(1:2)], fmt)
lines <- c(lines, md_table(fw[order(fw$dataset, fw$method), ]), "")

# Power per method, scenario and lfc
lines <- c(lines, "## Power (share of altered sets found at FDR < 0.05)", "")
p <- r[!is.na(r$power), ]
p$case <- paste0(p$scenario, " lfc ", p$lfc)
pa <- aggregate(power ~ dataset + method + case, p, mean)
pw <- reshape(pa, idvar = c("dataset", "method"), timevar = "case", direction = "wide")
names(pw) <- sub("^power\\.", "", names(pw))
pw[-(1:2)] <- lapply(pw[-(1:2)], fmt)
lines <- c(lines, md_table(pw[order(pw$dataset, pw$method), ]), "")

# Mixture vs quantile classes
mq <- aggregate(power ~ dataset + method, p[p$method %in% c("scgseca", "scgseca_quantile"), ], mean)
lines <- c(lines, "## Mixture classes vs quantile classes", "",
  "Mean power over every altered scenario, lfc and set size:", "")
for (i in seq_len(nrow(mq)))
  lines <- c(lines, sprintf("- %s, %s: %s", mq$dataset[i], mq$method[i], fmt(mq$power[i])))
lines <- c(lines, "")

# Cells left out by the mixture
nf <- aggregate(not_fitted ~ dataset, r[r$method == "scgseca", ], function(x) c(mean(x), max(x)))
lines <- c(lines, "## Cells left out (mixture not fitted)", "")
for (i in seq_len(nrow(nf)))
  lines <- c(lines, sprintf("- %s: mean %s, max %s of cells per case", nf$dataset[i],
                            fmt(nf$not_fitted[i, 1]), fmt(nf$not_fitted[i, 2])))
lines <- c(lines, "",
  "UCell and AUCell here are reimplementations of the published scores (Bioconductor was not reachable when this ran); rerun with the real packages before publication.")
writeLines(lines, outp)
cat(sprintf("wrote %s\n", outp))

# Run scGSECA with MSigDB Hallmark sets on every prepared application (all within-donor pairs of groups),
# then collect the results into one table.
#   Rscript Scripts/applications/run_hallmark.R <apps_dir> <hallmark_gmt> <out_dir> [cores]
args <- commandArgs(trailingOnly = TRUE)
apps_dir <- args[1]; gmt <- args[2]; out_dir <- args[3]; cores <- if (length(args) >= 4) as.integer(args[4]) else 4
rs <- file.path(R.home("bin"), "Rscript")
apps <- list.dirs(apps_dir, full.names = FALSE, recursive = FALSE)
run1 <- function(a) system2(rs, c("Scripts/R/run_scgseca.R", "--tpm", file.path(apps_dir, a, "tpm.rds"),
                                  "--metadata", file.path(apps_dir, a, "meta.csv"), "--feature", "group", "--donor", "donor",
                                  "--sets", gmt, "--mode", "1vs1", "--n-perm", "5000", "--out", file.path(out_dir, a)),
                            stdout = TRUE, stderr = TRUE)
invisible(parallel::mclapply(apps, run1, mc.cores = cores))
files <- list.files(out_dir, "\\.csv$", recursive = TRUE, full.names = TRUE)
files <- files[basename(dirname(files)) %in% apps]
all <- do.call(rbind, lapply(files, function(f) cbind(read.csv(f), app = basename(dirname(f)), contrast = sub("\\.csv$", "", basename(f)))))
write.csv(all, file.path(out_dir, "hallmark_all.csv"), row.names = FALSE)

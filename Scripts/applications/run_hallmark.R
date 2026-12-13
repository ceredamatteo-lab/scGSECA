# Run scGSECA with MSigDB Hallmark sets on prepared applications (all within-donor pairs of groups),
# then collect every application's results in out_dir into one table.
#   Rscript Scripts/applications/run_hallmark.R <apps_dir> <hallmark_gmt> <out_dir> [cores] [apps] [mouse_gmt]
#   apps: comma-separated application folders to run (default: all in apps_dir)
#   mouse_gmt: Hallmark sets with mouse symbols (MSigDB mh.all), used for applications whose name starts with kp_
args <- commandArgs(trailingOnly = TRUE)
apps_dir <- args[1]; gmt <- args[2]; out_dir <- args[3]; cores <- if (length(args) >= 4) as.integer(args[4]) else 4
apps <- list.dirs(apps_dir, full.names = FALSE, recursive = FALSE)
if (length(args) >= 5 && args[5] != "all") apps <- intersect(apps, strsplit(args[5], ",")[[1]])
mouse_gmt <- if (length(args) >= 6) args[6] else NA
is_mouse <- function(a) startsWith(a, "kp_")
if (any(is_mouse(apps)) && is.na(mouse_gmt)) stop("mouse applications need the mouse Hallmark gmt (6th argument)")
rs <- file.path(R.home("bin"), "Rscript")
run1 <- function(a) system2(rs, c("Scripts/R/run_scgseca.R", "--tpm", file.path(apps_dir, a, "tpm.rds"),
                                  "--metadata", file.path(apps_dir, a, "meta.csv"), "--feature", "group", "--donor", "donor",
                                  "--sets", if (is_mouse(a)) mouse_gmt else gmt, "--mode", "1vs1", "--n-perm", "5000",
                                  "--out", file.path(out_dir, a)),
                            stdout = TRUE, stderr = TRUE)
logs <- parallel::mclapply(apps, run1, mc.cores = cores)
for (i in seq_along(apps)) writeLines(logs[[i]], file.path(out_dir, paste0(apps[i], ".log")))
files <- list.files(out_dir, "\\.csv$", recursive = TRUE, full.names = TRUE)
files <- files[basename(dirname(files)) != basename(out_dir)]
all <- do.call(rbind, lapply(files, function(f) cbind(read.csv(f), app = basename(dirname(f)), contrast = sub("\\.csv$", "", basename(f)))))
write.csv(all, file.path(out_dir, "hallmark_all.csv"), row.names = FALSE)

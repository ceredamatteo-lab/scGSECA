# =============================================================================
# Title: Test Model Selection from Bootstrap GMM Results
# Description: Analyzes bootstrapped Gaussian mixture model results to select
#   the best-fitting model (unimodal vs. bimodal) for each cell. Applies fit
#   quality filters and selects the optimal model per cell based on BIC values
#   across bootstrap iterations.
# =============================================================================

# --- Command-Line Arguments --------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
path_test_comp_boot <- as.character(args[1])

# --- Load Packages -----------------------------------------------------------
suppressWarnings(suppressMessages(library(dplyr)))

# --- Source Scripts -----------------------------------------------------------
source("Scripts/01_preprocessing_FMM_component_analysis_internal_boot-2.R")
source("../GSECA/Scripts/config.R")

# --- Configuration -----------------------------------------------------------
path_results <- dirname(path_test_comp_boot)

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

# --- Parameters --------------------------------------------------------------
ncores <- 2
nboot <- gsub(".*_boot(\\d+).rds", "\\1", path_test_comp_boot)

# --- Load Bootstrap Results --------------------------------------------------
data_list <- readRDS(path_test_comp_boot)

# --- Collect All Parameters --------------------------------------------------
DF <- rbind.data.frame()

for (data in data_list) {
  df_means <- ldply(data$mu, function(c) { rbind(c) })
  df_sds <- ldply(data$sd, function(c) { rbind(c) })
  df_lambdas <- ldply(data$lambda, function(c) { rbind(c) })

  df <- cbind(data[, c("BIC", "sampleID", "n_comp", "boot")],
              df_means, df_sds, df_lambdas)

  DF <- rbind.data.frame(DF, df)
}

colnames(DF)[5:10] <- c("m1", "m2", "s1", "s2", "l1", "l2")

# --- Filter Fit Quality -----------------------------------------------------
DF$th1 <- DF$m1 + DF$s1
DF$pass_fit2 <- ifelse(
  DF$n_comp == 2 & DF$th1 < DF$m2 & DF$l1 > 0.1 & DF$l2 > 0.1,
  TRUE, FALSE
)
DF$selection <- TRUE
DF[which(DF$pass_fit2 == FALSE & DF$n_comp == 2), "selection"] <- FALSE

saveRDS(DF, file = file.path(path_results,
                             paste0("DF_allParameters_boot", nboot, ".rds")))

# --- Select Best Model by BIC -----------------------------------------------
res_BIC <- subset(DF, selection == TRUE) %>%
  group_by(boot, sampleID) %>%
  dplyr::slice_min(BIC)
res_BIC <- as.data.frame(res_BIC)

res_BIC <- res_BIC %>%
  group_by(sampleID) %>%
  mutate(mfs_model = names(which.max(table(n_comp))))

selection <- res_BIC %>%
  group_by(sampleID) %>%
  dplyr::slice(1)

saveRDS(selection, file = file.path(path_results,
                                    paste0("ParameterSuggestions_boot", nboot, ".rds")))

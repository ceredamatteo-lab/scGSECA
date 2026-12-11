# Source the scGSECA single-cell files relative to the repository root.
# testthat runs helpers with the working directory set to tests/testthat.
local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
  files <- c("Scripts/R/sc_classes.R", "Scripts/R/sc_score.R", "Scripts/R/sc_gseca.R",
             "Scripts/benchmark/implant.R", "Scripts/benchmark/methods.R",
             "Scripts/benchmark/datasets.R", "Scripts/benchmark/decide.R")
  for (f in file.path(root, files)) if (file.exists(f)) sys.source(f, envir = globalenv())
})

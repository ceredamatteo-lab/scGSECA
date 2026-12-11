root <- normalizePath(file.path(testthat::test_path(), "..", ".."))

test_that("1vs1 matches labels exactly: E5 vs E3 excludes E5.early", {
  lab <- setNames(c("E5", "E5.early", "E3", "E5", "E3"), paste0("c", 1:5))
  k <- make_contrasts(lab, "1vs1")
  expect_true("E5_vs_E3" %in% names(k) || "E3_vs_E5" %in% names(k))
  f <- k[[intersect(c("E5_vs_E3", "E3_vs_E5"), names(k))]]
  expect_setequal(names(f), c("c1", "c3", "c4", "c5"))
  expect_true(is.factor(f)); expect_equal(nlevels(f), 2)
})

test_that("labels with symbols keep both groups: CD4+ vs CD8+", {
  lab <- setNames(c("CD4+", "CD8+", "CD4+", "CD8+"), paste0("c", 1:4))
  k <- make_contrasts(lab, "1vs1")
  expect_equal(names(k), "CD4+_vs_CD8+")
  expect_equal(as.character(k[[1]][c("c1", "c2")]), c("CD4+", "CD8+"))
  expect_equal(levels(k[[1]])[2], "CD4+")          # level 2 = X = the first group named
})

test_that("clusters 0, 1, 2 give three named one-vs-rest contrasts", {
  lab <- setNames(c(0, 1, 2, 0, 1, 2), paste0("c", 1:6))
  k <- make_contrasts(lab, "1vsrest")
  expect_equal(names(k), c("0_vs_rest", "1_vs_rest", "2_vs_rest"))
  expect_equal(levels(k[["1_vs_rest"]]), c("rest", "1"))
  expect_equal(sum(k[["1_vs_rest"]] == "1"), 2)
})

test_that("a full command-line run writes one CSV and one PDF per contrast", {
  t <- toy(1, shift = 3); d <- tempfile(); dir.create(d)
  saveRDS(t$tpm, file.path(d, "tpm.rds"))
  meta <- data.frame(cell = names(t$cohort), group = as.character(t$cohort), donor = t$donor)
  utils::write.csv(meta, file.path(d, "meta.csv"), row.names = FALSE)
  writeLines(vapply(names(t$sets), function(s) paste(c(s, "na", t$sets[[s]]), collapse = "\t"), ""),
             file.path(d, "sets.gmt"))
  st <- system2("Rscript", c(file.path(root, "Scripts/R/run_scgseca.R"),
    "--tpm", file.path(d, "tpm.rds"), "--metadata", file.path(d, "meta.csv"), "--feature", "group",
    "--donor", "donor", "--sets", file.path(d, "sets.gmt"), "--mode", "1vs1", "--n-perm", "1000",
    "--out", file.path(d, "out")), stdout = TRUE, stderr = TRUE)
  expect_null(attr(st, "status"))
  expect_equal(sort(list.files(file.path(d, "out"))), c("X_vs_Y.csv", "X_vs_Y_ecmap.pdf"))
  r <- utils::read.csv(file.path(d, "out", "X_vs_Y.csv"))
  expect_lt(r$fdr[r$set == "s1"], 0.05); expect_gt(r$shift[r$set == "s1"], 0)
})

test_that("a missing argument exits with status 1", {
  st <- suppressWarnings(system2("Rscript", c(file.path(root, "Scripts/R/run_scgseca.R"), "--tpm", "x.rds"),
                                 stdout = TRUE, stderr = TRUE))
  expect_equal(attr(st, "status"), 1)
})

test_that("make -n help exits 0", {
  st <- suppressWarnings(system2("make", c("-C", root, "-n", "help"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(st, "status"))
})

# Helpers for realistic inputs.
cli_files <- function(meta_fun = NULL, tpm_df = FALSE, extra_sets = 0) {
  t <- toy(1, shift = 3); d <- tempfile(); dir.create(d)
  if (tpm_df) saveRDS(data.frame(ensembl_gene_id = rownames(t$tpm), t$tpm, check.names = FALSE), file.path(d, "tpm.rds"))
  else saveRDS(t$tpm, file.path(d, "tpm.rds"))
  meta <- data.frame(cell = names(t$cohort), group = as.character(t$cohort), donor = t$donor)
  if (is.null(meta_fun)) utils::write.csv(meta, file.path(d, "meta.csv"), row.names = FALSE, na = "")
  else meta_fun(meta, file.path(d, "meta.csv"))
  sets <- t$sets
  if (extra_sets) sets <- c(sets, setNames(lapply(seq_len(extra_sets), function(i) paste0("ENSG", i * 100 + 1:20)),
                                           paste0("junk", seq_len(extra_sets))))
  writeLines(c(vapply(names(sets), function(s) paste(c(s, "na", sets[[s]]), collapse = "\t"), ""), ""), file.path(d, "sets.gmt"))
  d
}
cli_run <- function(d, ...) {
  suppressWarnings(system2("Rscript", c(file.path(root, "Scripts/R/run_scgseca.R"),
    "--tpm", file.path(d, "tpm.rds"), "--metadata", file.path(d, "meta.csv"), "--feature", "group",
    "--sets", file.path(d, "sets.gmt"), "--out", file.path(d, "out"), ...), stdout = TRUE, stderr = TRUE))
}

test_that("one contrast that cannot run does not stop the others, and the exit status says so", {
  d <- cli_files(function(m, f) { m$group[m$donor == "d4"] <- "C"; utils::write.csv(m, f, row.names = FALSE) })
  st <- cli_run(d, "--donor", "donor", "--mode", "1vs1", "--n-perm", "200")
  expect_equal(attr(st, "status"), 1)
  out <- list.files(file.path(d, "out"))
  expect_true("X_vs_Y.csv" %in% out); expect_true("C_vs_X.error.txt" %in% out)
})

test_that("empty labels and donors are missing values, dropped with a message", {
  d <- cli_files(function(m, f) { m$group[1:5] <- NA; m$donor[6:8] <- NA; utils::write.csv(m, f, row.names = FALSE, na = "") })
  st <- cli_run(d, "--donor", "donor", "--mode", "1vs1", "--n-perm", "200")
  expect_null(attr(st, "status"))
  expect_equal(sort(list.files(file.path(d, "out"))), c("X_vs_Y.csv", "X_vs_Y_ecmap.pdf"))
  expect_true(any(grepl("8 cells .*missing", st)))
})

test_that("cell names as row names (write.table TSV, write.csv) are recognised", {
  for (w in list(function(m, f) utils::write.table(data.frame(m[-1], row.names = m$cell), sub("csv$", "tsv", f), sep = "\t", quote = FALSE),
                 function(m, f) utils::write.csv(data.frame(m[-1], row.names = m$cell), f))) {
    d <- cli_files(w); meta <- list.files(d, "^meta", full.names = TRUE)
    st <- suppressWarnings(system2("Rscript", c(file.path(root, "Scripts/R/run_scgseca.R"), "--tpm", file.path(d, "tpm.rds"),
      "--metadata", meta, "--feature", "group", "--donor", "donor", "--sets", file.path(d, "sets.gmt"),
      "--mode", "1vs1", "--n-perm", "200", "--out", file.path(d, "out")), stdout = TRUE, stderr = TRUE))
    expect_null(attr(st, "status")); expect_true(file.exists(file.path(d, "out", "X_vs_Y.csv")))
  }
})

test_that("a TPM data frame with a gene-id column (run_normalization.R output) is read as numbers", {
  d <- cli_files(tpm_df = TRUE)
  st <- cli_run(d, "--donor", "donor", "--mode", "1vs1", "--n-perm", "200")
  expect_null(attr(st, "status"))
})

test_that("the permutation count follows the sets that overlap the matrix", {
  d <- cli_files(extra_sets = 500)
  st <- cli_run(d, "--donor", "donor", "--mode", "1vs1")
  expect_null(attr(st, "status")); expect_true(any(grepl("n_perm 1000", st)))
})

test_that("an unknown flag is refused, and running without donors is announced", {
  d <- cli_files()
  st <- cli_run(d, "--donnor", "donor"); expect_equal(attr(st, "status"), 1); expect_true(any(grepl("--donnor", st, fixed = TRUE)))
  st <- cli_run(d, "--mode", "1vs1", "--n-perm", "200"); expect_true(any(grepl("without --donor", st)))
})

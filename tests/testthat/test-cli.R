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

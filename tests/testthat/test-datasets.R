test_that("parse_lawlor keeps beta cells with donors and maps Ensembl IDs to gene names", {
  d <- file.path(tempdir(), "lawlor_fixture"); dir.create(file.path(d, "gse86469"), recursive = TRUE, showWarnings = FALSE)
  writeLines(c('!Sample_title\t"a"\t"b"\t"c"',
               '!Sample_characteristics_ch1\t"cell type: Beta"\t"cell type: Alpha"\t"cell type: Beta"',
               '!Sample_characteristics_ch1\t"islet unos id: D1"\t"islet unos id: D1"\t"islet unos id: D2"'),
             gzfile(file.path(d, "gse86469", "GSE86469_series_matrix.txt.gz")))
  writeLines(c('"","a","b","c"', '"ENSG00000254647",10.6,0,3', '"ENSG00000115263",0,7,1.2', '"ENSG00000000000",5,5,5'),
             gzfile(file.path(d, "gse86469", "GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz")))
  old <- setwd(normalizePath(file.path(testthat::test_path(), "..", ".."))); on.exit(setwd(old))
  x <- parse_lawlor(d)
  expect_equal(colnames(x$counts), c("a", "c")); expect_equal(unname(x$donor), c("D1", "D2"))
  expect_equal(sort(rownames(x$counts)), c("GCG", "INS"))
  expect_equal(unname(x$counts["INS", ]), c(11, 3))
})

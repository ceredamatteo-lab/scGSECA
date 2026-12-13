test_that("tcell_meta reads tissue, subset and patient from Smart-seq2 T-cell IDs", {
  ids <- c("NTH10-0616A", "PTC14-0616P", "TTR3-20171208", "PTY5-0617", "T-CD4-10-20171208", "TTC1-ZL")
  m <- tcell_meta(ids)
  expect_equal(m$cell, c("NTH10-0616A", "PTC14-0616P", "TTR3-20171208", "TTC1-ZL"))   # TY and malformed IDs dropped
  expect_equal(m$tissue, c("normal", "blood", "tumour", "tumour"))
  expect_equal(m$subset, c("cd4", "cd8", "treg", "cd8"))
  expect_equal(m$donor, c("0616A", "0616P", "1208", "ZL"))                         # 2017MMDD dates -> MMDD
})

test_that("one_row_per_symbol keeps the row with the highest mean for a repeated symbol", {
  x <- matrix(c(1, 5, 2, 3, 9, 4), 3, dimnames = list(c("A", "A", "B"), c("c1", "c2")))
  y <- one_row_per_symbol(x)
  expect_equal(rownames(y), c("A", "B"))
  expect_equal(unname(y["A", ]), c(5, 9))
})

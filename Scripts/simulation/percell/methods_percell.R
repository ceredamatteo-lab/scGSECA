# Per-cell study (spec 2026-12-20): the compared methods on a per-cell case (tpm = log2-scale draws as TPM).
# scGSECA uses the per-cell mixture classes; UCell and AUCell the same donor-aware test as in the
# 2026-12-13 study (score_test with the random-set p-value); equal permutation counts.
PERCELL_METHODS <- list(
  scgseca = function(case, ref_mu1) {
    case <- sorted_case(case); run_scgseca(case, classes_mixture(case$counts, ref_mu1))
  },
  ucell_set = function(case, ref_mu1) {
    case <- sorted_case(case); score_test(case, ucell_contrib(case$counts), TRUE)
  },
  aucell_set = function(case, ref_mu1) {
    case <- sorted_case(case); score_test(case, aucell_contrib(case$counts), TRUE)
  }
)

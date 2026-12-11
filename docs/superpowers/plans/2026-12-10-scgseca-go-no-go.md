# GSECA for Single Cells Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Implement the corrected scGSECA and decide on real cells whether it is good enough to publish.

**Architecture:** Part A (Tasks 1-6) implements the method in small new files and benchmarks it on real cells with implanted changes. Part B (Tasks 7-8) connects it to the EC map and the command line and retires the old statistics; it starts only after Matteo's go.

**Tech Stack:** R >= 4.3, testthat, mixtools, plyr, matrixStats, limma, UCell, AUCell, scRNAseq, SingleCellExperiment, ComplexHeatmap.

**Spec:** `docs/superpowers/specs/2026-12-10-scgseca-go-no-go-design.md`

## Global Constraints

- Classes in this order: `LE, ME, HE1, HE2, HE3, HE4`, coded 1-6; not expressed = 0 and never tested.
- Two-component mixture for every cell; no unimodal branch.
- Input is TPM from a full-length protocol.
- Labels are shuffled only within a donor.
- Reported p = `max(p_label, p_set)`; every permutation p = `(1 + number of permuted logAS <= observed) / (n_perm + 1)`.
- Cells, donors, cohorts and genes are matched by name, never by position.
- No `suppressWarnings` around a statistical call; no package installation at load time.
- Run from the repository root. Tests: `Rscript -e 'testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'`
- Work on branch `sc-gseca-v2`. Do not push without Matteo's approval.

## Review Focus

1. Raw or UMI counts given by mistake: stop with a message about tied values, not a silent loss of cells. Task 1.
2. Donors present in only one cohort (healthy vs diabetic): excluded with a message; if none remain, stop and explain. Task 3.
3. Gene symbols in the sets, Ensembl IDs in the matrix: stop with "no gene set overlaps the matrix". Task 3.
4. Thousands of gene sets with few permutations: warn that FDR 0.05 cannot be reached by a single set. Task 3.
5. Cell names absent from the cohort table, or in another order: stop naming them, or match by name. Task 3.

## File Structure

| File | Responsibility |
|---|---|
| `Scripts/R/sc_classes.R` | TPM matrix to class matrix |
| `Scripts/R/sc_score.R` | Class counts per set, and AS |
| `Scripts/R/sc_gseca.R` | Permutation p-values and result table |
| `Scripts/benchmark/{implant,methods,datasets,run_benchmark}.R` | Benchmark |
| `tests/testthat/helper-source.R` | Source the files above; holds `toy()` |

---

# Part A: method and benchmark

### Task 1: Expression classes

**Files:** Create `Scripts/R/sc_classes.R`, `tests/testthat/helper-source.R`, `tests/testthat/test-classes.R`

**Interfaces:**
- Produces: `assign_classes(tpm, max_fail = 0.1, cores = 1)`: genes x cells matrix in, integer matrix out (0-6), fitted cells only, dimnames kept. `CLASS_NAMES`.

- [ ] **Step 1: Write the failing tests**

```r
cell <- function(n0 = 500) c(2^c(rnorm(900, -1, 1), rnorm(1100, 5, 1.5)), rep(0, n0))
mat <- function(k, f = cell) { m <- replicate(k, f()); dimnames(m) <- list(paste0("g", seq_len(nrow(m))), paste0("c", 1:k)); m }
test_that("classes follow expression and zeros stay out", {
  set.seed(1); m <- mat(3); k <- assign_classes(m)
  expect_equal(dimnames(k), dimnames(m)); expect_true(all(k[m == 0] == 0)); expect_true(all(k[m > 0] > 0))
  expect_true(all(diff(tapply(m[, 1], k[, 1], median)) > 0))
  expect_equal(unname(table(k[, 1])[c("3", "4", "5", "6")] / sum(k[, 1] >= 3)), rep(.25, 4), tolerance = .01, ignore_attr = TRUE)
})
test_that("a cell gets the same classes alone or with others", {
  set.seed(2); m <- mat(3); expect_equal(assign_classes(m)[, "c2"], assign_classes(m[, "c2", drop = FALSE])[, 1])
})
test_that("cells without zeros are accepted", { set.seed(3); expect_equal(ncol(assign_classes(mat(2, function() cell(0)))), 2) })
test_that("tied counts stop with an explanation", {
  set.seed(4); m <- mat(5, function() rnbinom(3000, mu = exp(c(rnorm(1500, -1), rnorm(1500, 2.5))), size = 2))
  expect_error(assign_classes(m), "same value")
})
```

- [ ] **Step 2: Run the tests.** Expected: FAIL, `could not find function "assign_classes"`
- [ ] **Step 3: Implement.** Port `GMM_posterior_bimodals()` and the class rules from `scGSECA_bimodal_config.R` into the new file without globals or printing. Fit log2 of values > 0, start at their 25th and 75th percentiles, keep the highest likelihood of 10 starts. Accept a fit with both weights >= 0.1 and mean1 + SD1 < mean2. LE: posterior of component 1 >= 0.8 or value below mean 1. HE: posterior of component 2 >= 0.8 or value above mean 2. ME: the rest. HE1-HE4: quartiles within HE. Report the number of cells left out. Above `max_fail`, stop; when the median cell has more than 5% of expressed genes at one value, the message says many genes have the same value and TPM from a full-length protocol is needed.
- [ ] **Step 4: Run the tests.** Expected: PASS
- [ ] **Step 5: Commit** `feat: one expression-class model for every cell`

### Task 2: Class counts and association score

**Files:** Create `Scripts/R/sc_score.R`, `tests/testthat/test-score.R`

**Interfaces:**
- Consumes: class matrix from Task 1
- Produces: `set_class_counts(classes, sets)`: list of six sets x cells matrices.
- Produces: `association_score(x, y)`: two n x 6 count matrices to a vector of log AS.

- [ ] **Step 1: Write the failing tests**

```r
x <- rbind(c(4000, 600, 1400, 1350, 1350, 1300), c(0, 5, 5, 5, 5, 5))
y <- rbind(c(3700, 650, 1450, 1400, 1400, 1400), c(0, 5, 5, 5, 5, 5))
test_that("reference values", {
  expect_equal(association_score(x, y), c(-9.53037277, 0), tolerance = 1e-6)
  expect_equal(association_score(x, y), association_score(y, x))
})
test_that("very strong differences stay finite and ordered", {
  a <- association_score(matrix(c(40000, 1e4, 1e4, 1e4, 1e4, 2e4), 1), matrix(c(30000, 12000, 12000, 12000, 12000, 22000), 1))
  expect_equal(a, -1557.308336, tolerance = 1e-6)
})
test_that("counts are gene-cell pairs", {
  k <- matrix(c(1, 1, 6, 0, 6, 6), 3, dimnames = list(c("a", "b", "c"), c("c1", "c2")))
  n <- set_class_counts(k, list(s = c("a", "b"), t = c("c", "zz")))
  expect_equal(n[[1]]["s", ], c(c1 = 2, c2 = 0)); expect_equal(n[[6]]["s", ], c(c1 = 0, c2 = 1)); expect_equal(n[[6]]["t", ], c(c1 = 1, c2 = 1))
})
```

- [ ] **Step 2: Run the tests.** Expected: FAIL, `could not find function "association_score"`
- [ ] **Step 3: Implement.** For each class, 2x2 table (in class, in the other five classes) by cohort; G = 2 * sum(obs * log(obs / exp)) with 0 * log(0) = 0; log p from `pchisq(G, 1, lower.tail = FALSE, log.p = TRUE)`. AS: `pchisq(-2 * sum(log p), 12, lower.tail = FALSE, log.p = TRUE)`. Vectorise over rows.
- [ ] **Step 4: Run the tests.** Expected: PASS
- [ ] **Step 5: Commit** `feat: association score on the log scale`

### Task 3: scGSECA with permutation significance

**Files:** Create `Scripts/R/sc_gseca.R`, `tests/testthat/test-gseca.R`; extend `helper-source.R`

**Interfaces:**
- Consumes: Tasks 1 and 2
- Produces: `scgseca(classes, cohort, sets, donor = NULL, n_perm = max(1000, 20 * length(sets)), min_size = 10, seed = 1)`. `cohort`: two-level factor named by cell; changes are level 2 minus level 1. `donor`: character named by cell; `NULL` means one sample. Returns a data frame `set, n_genes, logAS, p_label, p_set, p, fdr, n_donors`, then `delta_<class>` (difference in class share) and `agree_<class>` (donors with the same sign) per class. Attribute `scope` is `"donors"` or `"single sample"`.

- [ ] **Step 1: Add `toy()` to the helper**

```r
toy <- function(seed, nd = 4, nc = 30, ng = 2000, depth = 1, shift = 1) {
  set.seed(seed); donor <- rep(paste0("d", 1:nd), each = 2 * nc); names(donor) <- paste0("c", seq_along(donor))
  cohort <- setNames(factor(rep(rep(c("Y", "X"), each = nc), nd), levels = c("Y", "X")), names(donor))
  mu <- exp(ifelse(runif(ng) < .5, rnorm(ng, -1), rnorm(ng, 2.5))) * matrix(2^rnorm(ng * nd, 0, .4), ng)[, rep(1:nd, each = 2 * nc)]
  sets <- setNames(lapply(1:40, function(i) sample(paste0("g", 1:ng), 50)), paste0("s", 1:40))
  rownames(mu) <- paste0("g", 1:ng); mu[, cohort == "X"] <- mu[, cohort == "X"] * depth
  mu[sets$s1, cohort == "X"] <- mu[sets$s1, cohort == "X"] * shift
  y <- matrix(rnbinom(length(mu), mu = mu, size = 2), ng, dimnames = list(rownames(mu), names(donor)))
  r <- y / exp(rnorm(ng, 8, .7)); list(tpm = t(t(r) / colSums(r)) * 1e6, donor = donor, cohort = cohort, sets = sets)
}
```

- [ ] **Step 2: Write the failing tests**

```r
run <- function(t, ...) scgseca(assign_classes(t$tpm), t$cohort, t$sets, t$donor, n_perm = 400, ...)
test_that("null sets are controlled, also with unequal depth", {
  f <- function(d) mean(unlist(lapply(1:5, function(s) run(toy(s, depth = d))$p <= .05)))
  expect_lt(f(1), .08); expect_lt(f(.5), .08)
})
test_that("a raised set is found with the right direction", {
  r <- run(toy(1, shift = 3)); i <- r$set == "s1"
  expect_lt(r$fdr[i], .05); expect_gt(r$delta_HE4[i], 0); expect_lt(r$delta_LE[i], 0); expect_equal(r$agree_HE4[i], 4)
})
test_that("input order is irrelevant", {
  t <- toy(2); k <- assign_classes(t$tpm); a <- scgseca(k, t$cohort, t$sets, t$donor, n_perm = 100)
  expect_equal(scgseca(k[, sample(ncol(k))], sample(t$cohort), t$sets, rev(t$donor), n_perm = 100), a)
})
test_that("donors in one cohort only are excluded or refused", {
  t <- toy(3); k <- assign_classes(t$tpm); g <- t$cohort; g[t$donor == "d1"] <- "X"
  expect_message(r <- scgseca(k, g, t$sets, t$donor, n_perm = 100), "d1"); expect_equal(unique(r$n_donors), 3)
  g[] <- ifelse(t$donor %in% c("d1", "d2"), "X", "Y"); expect_error(scgseca(k, g, t$sets, t$donor), "same donors in both cohorts")
})
test_that("bad input is named", {
  t <- toy(4); k <- assign_classes(t$tpm)
  expect_error(scgseca(k, t$cohort[-1], t$sets, t$donor), "c1")
  expect_error(scgseca(k, t$cohort, list(s = paste0("ENSG", 1:20)), t$donor), "no gene set overlaps")
  expect_warning(scgseca(k, t$cohort, t$sets, t$donor, n_perm = 100), "n_perm")
  expect_equal(attr(scgseca(k, t$cohort, t$sets, n_perm = 1000), "scope"), "single sample")
})
```

- [ ] **Step 3: Run the tests.** Expected: FAIL, `could not find function "scgseca"`
- [ ] **Step 4: Implement.** Put cells in name order before using the seed. `p_label`: shuffle cohort within donor; get X counts by multiplying each sets x cells matrix by the permuted label matrix; Y = total minus X. `p_set`: rank genes by the number of cells expressing them, cut into 10 equal bins, draw random sets with the same number of genes per bin, and sum gene-level class counts. Warn when `length(sets) / (n_perm + 1) > 0.05`. Wrap the 100- and 400-permutation calls in the tests with `suppressWarnings` only where the warning is not under test.
- [ ] **Step 5: Run the tests.** Expected: PASS
- [ ] **Step 6: Commit** `feat: scGSECA with label and gene-set permutation`

### Task 4: Implanted changes in real cells

**Files:** Create `Scripts/benchmark/implant.R`, `tests/testthat/test-implant.R`

**Interfaces:**
- Produces: `make_case(counts, donor, scenario, lfc, set_size, seed, n_sets = 100, n_alt = 10)`: `list(counts, donor, cohort, sets, altered)`.

Cells of one type are split at random into cohorts X and Y within each donor, so there is no true difference before implanting. Sets come from genes detected in at least 10% of cells; altered sets do not overlap. Changes use binomial thinning.

| Scenario | Change |
|---|---|
| `null` | none |
| `depth` | every gene in X kept with probability 0.5 |
| `uniform` | altered genes in all X cells, probability `2^-lfc` |
| `cells` | altered genes in 25% of X cells of each donor, probability `2^-(3 * lfc)` |
| `both` | half of the altered genes thinned in X, half in Y, probability `2^-lfc` |

- [ ] **Step 1: Write the failing tests** on a 1000-gene Poisson(20) matrix, 4 donors x 40 cells, `lfc = 1`, `set_size = 50`: each donor has 20 cells per cohort; `null` returns identical counts and no altered sets; `uniform` gives an X/Y ratio of 0.45-0.55 for altered genes and identical values elsewhere; `cells` changes exactly 5 X cells per donor; `both` gives a total ratio of 0.95-1.05; the same seed repeats exactly.
- [ ] **Step 2: Run.** Expected: FAIL, `could not find function "make_case"`
- [ ] **Step 3: Implement `make_case()`**
- [ ] **Step 4: Run.** Expected: PASS
- [ ] **Step 5: Commit** `feat: implanted changes for benchmarking`

### Task 5: Compared methods

**Files:** Create `Scripts/benchmark/methods.R`, `tests/testthat/test-methods.R`

**Interfaces:**
- Consumes: `make_case()`, `assign_classes()`, `scgseca()`
- Produces: `METHODS`, named list of `f(case, lengths)` returning p-values named by set. `lengths`: exonic length named by gene.

| Name | Definition |
|---|---|
| `scgseca` | Task 3 on TPM |
| `scgseca_quantile` | same, classes cut at `0, .16, .32, .48, .64, .80, 1` of expressed genes; shows what the mixture adds |
| `ucell`, `aucell` | package scores; mean X-Y difference summed over donors; labels shuffled within donor, two-sided |
| `ucell_set`, `aucell_set` | same, with the larger of label and random-set p-values, so the null matches scGSECA |
| `fry_mixed` | counts summed by donor and cohort, log2(CPM + 1), `limma::fry` with donor as block, `PValue.Mixed` |

All permutation methods use 1,000 permutations here.

- [ ] **Step 1: Write the failing tests:** on a `uniform` case with `lfc = 2`, each method returns names equal to `names(case$sets)`, values in 0-1 without NA, median p of altered sets < 0.02, and the same result after shuffling cell columns (tolerance 1e-8).
- [ ] **Step 2: Run.** Expected: FAIL, `object 'METHODS' not found`
- [ ] **Step 3: Implement.** Put cells in name order and set the seed inside each method; strip `_UCell` from names.
- [ ] **Step 4: Run.** Expected: PASS
- [ ] **Step 5: Commit** `feat: common interface for compared methods`

### Task 6: Run the benchmark and decide

**Files:** Create `Scripts/benchmark/datasets.R`, `Scripts/benchmark/run_benchmark.R`, `tests/testthat/test-decide.R`; output `Results/benchmark/`

**Interfaces:**
- Consumes: `make_case()`, `METHODS`
- Produces: `load_dataset(name)`: `list(counts, donor, lengths)`; `decide(results)`: `list(calibrated, power_ok, direction_ok, go, table)`. `results` columns: `dataset, seed, set_size, scenario, lfc, method, fpr, power, direction`.

| Dataset | Source | Cells |
|---|---|---|
| `pancreas` | `scRNAseq::SegerstolpePancreasData()`, E-MTAB-5061 | alpha cells passing the authors' quality flag |
| `gbm` | GSE84465 counts and cell annotation from GEO | most frequent annotated cell type |

Gene lengths: column `length` of `annotation/reference_hg19_GRCh37_proteincoding_lengths.rds` (exonic), never `width`. Grid: five scenarios; `lfc` 0.25, 0.5, 1; `set_size` 25, 100; 50 seeds. FPR: share of unaltered sets with p <= 0.05. Power: share of altered sets with BH FDR <= 0.05.

- [ ] **Step 1: Write the failing tests** for `decide()` on hand-made results: all rules met gives `go` TRUE; null FPR 0.09 gives `calibrated` FALSE; depth FPR 0.09 likewise; power 0.12 below UCell gives `power_ok` FALSE; power 0.08 below gives TRUE; direction 0.85 gives `direction_ok` FALSE; failure on one dataset only gives `go` FALSE.
- [ ] **Step 2: Run.** Expected: FAIL, `could not find function "decide"`
- [ ] **Step 3: Implement `decide()`** as the go rule in the spec, comparing `scgseca` with `ucell_set` and `aucell_set`; report the gap to `ucell` and `aucell` beside it.
- [ ] **Step 4: Run.** Expected: PASS
- [ ] **Step 5: Implement `load_dataset()`.** Stop if a needed column is absent, listing those present. Drop donors with fewer than 20 cells. Print cells per donor and the share of cells the mixture could not fit.
- [ ] **Step 6: Time one seed** with `--seeds 1`, and report the projected total before continuing.
- [ ] **Step 7: Run** `Rscript Scripts/benchmark/run_benchmark.R --seeds 1:50 --out Results/benchmark/results.csv`, then `--decide`.
- [ ] **Step 8: Write `Results/benchmark/summary.md`:** the three rules, FPR and power for every method and scenario, whether the mixture beats quantile classes, and cells left out. Commit.
- [ ] **Step 9: STOP. Matteo reviews the result and decides whether Part B starts.**

---

# Part B: connect to the repository (only after "go")

### Task 7: EC map from the new results

**Files:** Create `Scripts/R/sc_ecmap.R`, `tests/testthat/test-ecmap.R`

**Interfaces:**
- Consumes: the `scgseca()` data frame
- Produces: `sc_ecmap(result, fdr = 0.05, top = 20, file = NULL)`: a ComplexHeatmap object, or `NULL` with a message when no set passes.

- [ ] **Step 1: Write the failing tests:** rows ordered by `logAS`; six columns in class order; only sets with FDR <= `fdr`; `top` respected; `NULL` with a message when none pass; a PDF is written when `file` is given.
- [ ] **Step 2: Run.** Expected: FAIL
- [ ] **Step 3: Implement,** porting the triangle drawing from `GSECA.ECmap()` (`scGSECA_general_config.R:787-1022`); side bars show `-logAS / log(10)` and donor agreement.
- [ ] **Step 4: Run.** Expected: PASS. **Step 5: Commit** `feat: EC map for single-cell results`

### Task 8: One command line, old statistics retired

**Files:** Create `Scripts/R/contrasts.R`, `Scripts/R/run_scgseca.R`, `README.md`, `tests/testthat/test-cli.R`. Move to `Scripts/legacy/`: `scGSECA_general_config.R`, `scGSECA_bimodal_config.R`, `scGSECA_unimodal_config.R`, `scPreprocessing_config.R`, `run_preprocessing.R`, `run_discretization.R`, `run_gseca*.R`, `jenks.R`, `scGSECA_filterResults_visualizeMultipleComparisons.R`. Modify `makefile`, `Rules/scgseca.mk`, `Rules/results.mk`.

**Interfaces:**
- Produces: `make_contrasts(labels, mode = c("1vsrest", "1vs1"))`: named list of two-level factors named by cell.
- Produces: `run_scgseca.R --tpm F --metadata F --feature COL --donor COL --sets F --mode M --out DIR`.

- [ ] **Step 1: Write the failing tests:** `E5` vs `E3` excludes `E5.early`; `CD4+` vs `CD8+` returns both groups; clusters 0, 1, 2 give three named contrasts; a full run on `toy()` files writes one CSV and one PDF per contrast; a missing argument exits with status 1; `make -n help` exits 0.
- [ ] **Step 2: Run.** Expected: FAIL
- [ ] **Step 3: Implement,** matching labels with `%in%` and naming with `as.character()`. Add `Scripts/legacy/README.md` stating that these files contain known errors and must not be used for new results.
- [ ] **Step 4: Run the whole test suite.** Expected: PASS. **Step 5: Commit** `feat: single command line; retire old statistics`

# scGSECA simulation benchmark Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A GSECA-style simulation benchmark of scGSECA on Smart-seq-like simulated cells (fitted to three real datasets), with a sparsity confounder, a realism check, results and a supplementary figure.

**Architecture:** `Scripts/simulation/` holds a parameter fitter (fit.R), a simulator and case builder (simulate.R) returning the same case list as `make_case()`, a metrics helper and runner (run_simulation.R) that reuses `Scripts/benchmark/methods.R`, and a summary/figure step. Fitting and runs happen on cgb-tower.

**Tech Stack:** R 4.x (base, stats, parallel, limma), existing scGSECA code; Python matplotlib for the figure.

**Spec:** docs/superpowers/specs/2026-12-13-scgseca-simulation-design.md

## Global Constraints

- Branch sc-gseca-v2; push only to that branch. Compute on cgb-tower (8 cores).
- No suppressWarnings around statistical calls; no installs at load time; match genes, cells, donors by name.
- Equal permutation counts across methods: `n_perm_for(length(case$sets))`.
- Simulator parameters fitted by the spec's rule, fixed before any method runs on simulated data; never refitted after results.
- Main grid 6 donors × 30 cells per cohort per donor; size sweep donors {4, 8} × cells {15, 50}.
- P ∈ {25, 100}; β ∈ {0.05, 0.25}; γ ∈ {0.25, 0.5}; fc ∈ {1.5, 2, 3}; D_s ∈ {1.5, 3, 10}; fc_d ∈ {1, 1.25}; sparsity shift: median detected genes per X cell 20% lower.
- Seeds: nulls 1–10, other studies 1–5 (offset by 1000 per study so studies never share a seed: null 1001–1010, sparsity_null 2001–2010, fc 3001–3005, dispersion 4001–4005, fc_confounded 5001–5005, dispersion_confounded 6001–6005, size 7001–7005).
- Budget ≤ 24 h; if over, cut non-null replicates to 3, then drop the size sweep's fold-change arm. Null replicates never cut.
- Type I error = fraction of unaltered sets with p ≤ 0.05; power/precision/F1 at BH FDR ≤ 0.05.

## Review Focus

1. Genes with zero variance or never zero in real data: φ and dropout must stay finite (test in Task 1).
2. A gene pool too small for disjoint altered genes: N sets lowered by the spec's rule, never an error or overlap (test in Task 2).
3. Dispersion study at fc_d = 1 must keep the mean of altered genes in X (test in Task 2).
4. Simulated cells must pass scGSECA's tie check (expressed-value ties ≤ 5% in the median cell) — a simulator producing too many identical small counts after TPM would make every case fail (test in Task 2).
5. A resumed run must not duplicate rows (test in Task 3).

---

### Task 1: Fit simulator parameters

**Files:**
- Create: `Scripts/simulation/fit.R`
- Test: `tests/testthat/test-simulation.R`
- Modify: `tests/testthat/helper-source.R` (source fit.R and simulate.R)

**Interfaces:**
- Produces: `fit_sim_params(counts: integer matrix genes×cells, donor: named chr, lengths: named num) -> list(mu: named num (per-million mean), phi: named num, drop: c(k=, x0=), lib: num vector, sigma_d: num, lengths: named num, pool: chr)`; `nb_zero(mu, phi, lib) -> num` (expected NB zero fraction per gene averaged over libraries); `drop_prob(mu, drop) -> num`.

- [ ] **Step 1: Write the failing tests** (`test-simulation.R`)

```r
test_that("fit_sim_params recovers NB means and dispersions and stays finite", {
  set.seed(1); g <- 400; n <- 300
  mu <- setNames(exp(runif(g, log(5), log(500))), paste0("g", 1:g)); lib <- rep(1e6, n)
  phi <- 0.5
  y <- matrix(rnbinom(g * n, mu = rep(mu, n), size = 1 / phi), g, dimnames = list(names(mu), paste0("c", 1:n)))
  y[1, ] <- 7L                                   # zero variance, never zero
  donor <- setNames(rep(c("a", "b", "c"), each = 100), colnames(y))
  p <- fit_sim_params(y, donor, setNames(rep(1000, g), names(mu)))
  expect_true(all(is.finite(p$phi)) && all(p$phi >= 0.01))
  expect_equal(median(p$phi[-1]), phi, tolerance = 0.15)
  expect_equal(unname(cor(log(p$mu[-1]), log(mu[-1]))) > 0.99, TRUE)
  expect_true(all(is.finite(drop_prob(p$mu, p$drop))))
  expect_gte(p$sigma_d, 0.05)
  expect_setequal(names(p$lengths), p$pool)
})
test_that("drop_prob falls with mean", {
  expect_true(drop_prob(1, c(k = 2, x0 = 1)) > drop_prob(100, c(k = 2, x0 = 1)))
})
```

- [ ] **Step 2: Run; expect FAIL** (`could not find function "fit_sim_params"`)

Run: `cd tests/testthat && Rscript -e 'testthat::test_file("test-simulation.R")'`

- [ ] **Step 3: Implement in `Scripts/simulation/fit.R`**

Genes kept: ≥ 3 cells with counts > 0 and present in `lengths`. `mu` = mean over cells of counts·1e6/lib; φ by method of moments on lib-normalised counts, `stats::loess(log φ ~ log mu)` trend, floor 0.01 (genes with non-positive raw estimate take the trend). Excess zero = observed zero fraction − `nb_zero`; fit `k, x0` by `stats::nls` (start k = 1, x0 = median log mu) on genes with excess > 0, falling back to `optim` least squares if nls fails. `sigma_d`: SD of donor log pseudobulk means minus sampling variance (Poisson approximation), floor 0.05. `pool`: genes detected in ≥ 10% of cells.

- [ ] **Step 4: Run; expect PASS.** Then the whole suite: `Rscript -e 'testthat::test_dir("tests/testthat")'` → 0 failures.
- [ ] **Step 5: Commit** `git commit -m "simulation: fit NB, dropout and donor parameters"`

### Task 2: Simulate cells and build cases

**Files:**
- Create: `Scripts/simulation/simulate.R`
- Test: `tests/testthat/test-simulation.R`

**Interfaces:**
- Consumes: Task 1 `fit_sim_params` list.
- Produces:
  - `simulate_counts(params, n_donor: int, n_cell: int, mult: matrix|NULL, disp: matrix|NULL, x0_shift: num = 0, seed: int) -> list(counts, donor, cohort)` — cells named `d{i}_{X|Y}{j}`, cohort factor levels c("Y","X"); `mult`, `disp` are genes×X-cells multipliers on mean and dispersion (NULL = 1); `x0_shift` applied to X cells only.
  - `calibrate_x0_shift(params, target = 0.2, seed = 1) -> num` (bisection, tolerance 0.01 on the relative drop in median detected genes per X cell).
  - `make_sim_case(params, study, P, beta, gamma, fc = 1, Ds = 1, fcd = 1, x0_shift = 0, n_donor = 6, n_cell = 30, seed, n_sets = 1000) -> list(counts, donor, cohort, sets, altered, direction)` where `study ∈ c("null","sparsity_null","fc","dispersion","fc_confounded","dispersion_confounded")`, `direction` named ±1 over altered sets; `lengths` for TPM are `params$lengths`.

- [ ] **Step 1: Write the failing tests**

```r
p_toy <- local({ set.seed(2); g <- 3000; y <- matrix(rnbinom(g * 120, mu = rep(exp(runif(g, 0, 6)), 120), size = 2), g,
  dimnames = list(paste0("g", 1:g), paste0("c", 1:120))); fit_sim_params(y, setNames(rep(c("a","b","c"), 40), colnames(y)), setNames(rep(1500, g), rownames(y))) })
test_that("make_sim_case builds within-donor cohorts and disjoint altered sets", {
  cs <- make_sim_case(p_toy, "fc", P = 25, beta = 0.25, gamma = 0.5, fc = 2, n_donor = 4, n_cell = 10, seed = 1, n_sets = 40)
  expect_equal(levels(cs$cohort), c("Y", "X")); expect_true(all(table(cs$donor, cs$cohort) == 10))
  alt <- unlist(lapply(cs$sets[cs$altered], head, round(25 * 0.5))); expect_false(anyDuplicated(alt) > 0)
  expect_equal(length(cs$altered), 10); expect_setequal(unique(cs$direction), c(-1, 1))
})
test_that("too small a pool lowers the number of sets by the spec rule", {
  cs <- make_sim_case(p_toy, "fc", P = 100, beta = 0.25, gamma = 0.5, fc = 2, n_donor = 2, n_cell = 5, seed = 1)
  expect_equal(length(cs$sets), min(1000, floor(length(p_toy$pool) / (2 * 0.25 * 0.5 * 100))))
})
test_that("dispersion at fcd 1 keeps the mean and raises the variance", {
  a <- make_sim_case(p_toy, "dispersion", P = 25, beta = 0.25, gamma = 1, Ds = 10, fcd = 1, n_donor = 1, n_cell = 400, seed = 3, n_sets = 8)
  g <- unlist(a$sets[a$altered]); x <- a$cohort == "X"
  r <- a$counts[g, x] / colSums(a$counts[, x]); s <- a$counts[g, !x] / colSums(a$counts[, !x])
  expect_equal(mean(rowMeans(r)) / mean(rowMeans(s)), 1, tolerance = 0.1)
  expect_gt(median(apply(r, 1, var) / apply(s, 1, var)), 2)
})
test_that("the sparsity shift lowers detected genes per X cell by about 20%", {
  sh <- calibrate_x0_shift(p_toy, 0.2, seed = 1)
  cs <- make_sim_case(p_toy, "sparsity_null", P = 25, beta = 0, gamma = 0, x0_shift = sh, n_donor = 2, n_cell = 50, seed = 4, n_sets = 10)
  det <- colSums(cs$counts > 0); x <- cs$cohort == "X"
  expect_equal(1 - median(det[x]) / median(det[!x]), 0.2, tolerance = 0.04)
})
test_that("simulated cells pass scGSECA's tie check", {
  cs <- make_sim_case(p_toy, "null", P = 25, beta = 0, gamma = 0, n_donor = 2, n_cell = 10, seed = 5, n_sets = 10)
  expect_silent(assign_classes(to_tpm(cs$counts, p_toy$lengths)))
})
```

- [ ] **Step 2: Run; expect FAIL** (missing functions).
- [ ] **Step 3: Implement in `Scripts/simulation/simulate.R`.** Counts: `rnbinom(mu = L_c · mu_g/1e6 · e^{offset} · mult, size = 1/(phi_g · disp))`, offsets `rnorm(sd = sigma_d)` per donor×gene, L_c sampled from `params$lib`; then dropout: each positive set to 0 with `drop_prob(mu_g, c(k, x0 + shift_c))`. Sets: altered genes drawn without replacement from `pool`, γ·P per altered set, rest of each set drawn from pool minus all altered genes; first half of altered sets direction +1 (mult fc), second half −1 (mult 1/fc); dispersion study multiplies disp by Ds and mult by fcd. `*_confounded` and `sparsity_null` use `x0_shift`. Set names `set%04d`.
- [ ] **Step 4: Run; expect PASS; whole suite 0 failures.**
- [ ] **Step 5: Commit** `git commit -m "simulation: simulator and case builder"`

### Task 3: Metrics and runner

**Files:**
- Create: `Scripts/simulation/run_simulation.R` (CLI), `Scripts/simulation/metrics.R`
- Test: `tests/testthat/test-simulation.R`

**Interfaces:**
- Consumes: Task 2 `make_sim_case`; `METHODS`, `run_scgseca`, `sorted_case`, `to_tpm` from `Scripts/benchmark/methods.R`.
- Produces: `sim_metrics(p: named num, case, shift: named num|NULL) -> data.frame(fpr, power, precision, f1, direction, n_altered, n_sets)`; `sim_grid() -> data.frame(study, P, beta, gamma, fc, Ds, fcd, n_donor, n_cell, seed)` with exactly 1,080 rows; CLI `Rscript Scripts/simulation/run_simulation.R --params DIR --dataset NAME --out FILE [--cores 8] [--rows A:B]` appending one row per case × method with columns `dataset, study, P, beta, gamma, fc, Ds, fcd, n_donor, n_cell, seed, method, fpr, power, precision, f1, direction, n_sets, seconds`, skipping keys already in FILE.

- [ ] **Step 1: Write the failing tests**

```r
test_that("sim_metrics counts calls correctly", {
  cs <- list(sets = setNames(vector("list", 10), sprintf("set%04d", 1:10)), altered = sprintf("set%04d", 1:4),
             direction = setNames(c(1, 1, -1, -1), sprintf("set%04d", 1:4)))
  p <- setNames(c(1e-4, 1e-4, 1e-4, 0.9, 0.01, rep(0.5, 5)), names(cs$sets))
  m <- sim_metrics(p, cs, shift = setNames(c(.3, -.2, -.4, .1, rep(0, 6)), names(cs$sets)))
  expect_equal(m$fpr, 1 / 6); expect_equal(m$power, 3 / 4)
  expect_equal(m$direction, 2 / 3); expect_equal(m$n_sets, 10)
})
test_that("sim_grid has the spec's 1,080 cases per fit", {
  g <- sim_grid(); expect_equal(nrow(g), 1080)
  expect_equal(sum(g$study %in% c("null", "sparsity_null")), 200)
})
```

Plus a runner test: run `--rows 1:1` twice on a toy params file into one CSV; expect the CSV to have exactly `length(methods)` rows (no duplicate on resume).

- [ ] **Step 2: Run; expect FAIL.**
- [ ] **Step 3: Implement.** `sim_metrics`: unaltered fpr at p ≤ 0.05; BH over all sets for calls; precision = TP/(TP+FP) (NA if no calls); F1 from precision and power; direction only when `shift` given and study is fc or fc_confounded. Runner: x0 shift from `calibrate_x0_shift` cached in the params dir; methods scgseca, ucell_set, aucell_set, fry_mixed; `parallel::mclapply` over grid rows; results appended under a lock file per process chunk.
- [ ] **Step 4: Run; expect PASS; suite 0 failures.**
- [ ] **Step 5: Commit** `git commit -m "simulation: metrics, grid and runner"`

### Task 4: Fit, realism check and pilot on cgb-tower

**Files:** Create `Scripts/simulation/fit_datasets.R` (fits the three datasets with `load_dataset`, saves `<params_dir>/<dataset>.rds`, writes `realism.csv`: per dataset, real vs simulated median detected genes per cell, IQR, zero fraction by mean decile, library-size quartiles, median tie fraction).

- [ ] **Step 1:** Run on tower: `Rscript Scripts/simulation/fit_datasets.R --data <data> --out Results/simulation/params`. Expected: three `.rds`, `realism.csv`.
- [ ] **Step 2:** Read realism.csv: report whether simulated median detected genes lies in the real IQR per dataset (no refit, per spec).
- [ ] **Step 3:** Pilot: one case per study at the largest setting (P 100, β 0.25, γ 0.5, 8 donors × 50 cells), all methods, time it; project total hours for 3,240 cases at 8 cores; apply the budget rule if > 24 h and ledger the ruling.
- [ ] **Step 4: Commit** params, realism.csv (`git commit -m "simulation: fitted parameters, realism check, pilot timing"`).

### Task 5: Full run

- [ ] **Step 1:** Run the grid for the three datasets in background on tower, `--cores 8`, into `Results/simulation/results.csv`.
- [ ] **Step 2:** Verify completeness: 3 × 1,080 × 4 rows (or the budget-cut count), no duplicates.
- [ ] **Step 3: Commit** results.csv.

### Task 6: Summary, pre-stated reading and figure

**Files:** Create `Scripts/simulation/summarize_sim.R` (writes `Results/simulation/summary.md`), `Scripts/figures/simulation_figure.py` (writes `Results/figures/fig_simulation.png`).

- [ ] **Step 1:** Summary applies the spec's three readings: (1) every null and sparsity-null grid cell's mean scGSECA fpr ≤ 0.075, listing any above; (2) dispersion: mean power scGSECA − max(ucell_set, aucell_set) ≥ 0.10 in all three fits; (3) fold-change power, F1, direction reported.
- [ ] **Step 2:** Figure: (a) realism (zero fraction vs mean, real vs simulated, one dataset per colour); (b) type I error by study (null, sparsity null) and method with 0.05 and 0.075 lines; (c) power and F1 by fc (fold-change and confounded arms); (d) power by D_s (dispersion and confounded). Check with the figure-style render check and crops.
- [ ] **Step 3: Commit** summary, figure, scripts; push to sc-gseca-v2.

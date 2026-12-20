# Per-cell bimodal simulation study — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Test scGSECA with the original per-cell mixture classes (known errors fixed) against UCell and AUCell on cells simulated one at a time from per-cell bimodal fits, with a pre-stated verdict.

**Architecture:** A deterministic per-cell mixture classifier (Scripts/R/sc_mixture.R), checked against mixtools on real cells; a per-cell simulator fitted to real cells by type (Scripts/simulation/percell/); a runner, summary and figure reusing the 2026-12-13 metrics and methods.

**Tech Stack:** R (base, testthat, parallel; mixtools only for the reference fits and the validation gate), Python/matplotlib for the figure. Runs on cgb-tower, env prj-p-ktlb2yz6zncs-r.

**Spec:** docs/superpowers/specs/2026-12-20-scgseca-percell-bimodal-design.md

## Global Constraints

- Pre-registered: nothing in the simulator, grid or verdict changes after any method has run on simulated data.
- NE threshold TPM < 1; classes NE, LE, ME, HE1, HE2, HE3, HE4 = 0..6; posterior cut-off 0.8.
- One-component BIC penalty 2·log(n_expressed); two-component 5·log(n_expressed).
- Unimodal/bimodal call: majority of nboot = 10 bootstrap rounds; two-component fit must satisfy m1 + s1 < m2 and both λ > 0.1, at most 10 tries per round, else the round votes unimodal.
- Unimodal cell: all expressed genes LE if the cell's mean < dataset median μ1 of bimodal real cells, else ME.
- Types with < 30 cells dropped; pool = genes with TPM ≥ 1 in ≥ 10 % of the used cells; pseudo-count 0.5 in q_tg, n_tg.
- Simulated donors tied to one real donor each, cycling when there are more; never "any donor".
- Altered set: fixed round(γ·P) genes, switched in every X cell; half on, half off; off leaves NE as NE.
- Detection loss: X cells' median detected genes −20 %.
- Grid: P {25, 100} × β {0.05, 0.25} × γ {0.1, 0.25, 0.5} × 3 seeds, 6 donors × 30 cells; nulls 10 seeds + size sweep n_donor {4, 8} × n_cell {15, 50}; 1,000 sets, altered genes ≤ 10 % of pool.
- Methods scGSECA (mixture classes), UCell, AUCell; permutations max(1000, 20 × sets).
- No suppressWarnings around statistical calls; no package installs at load time; match cells, donors, genes and sets by name.

## Review Focus

1. A cell with very few expressed genes (< 50): EM must not fail; the cell is called unimodal and classed by the unimodal rule (Task 2 test).
2. Ties among expressed values (rounded TPM): EM initialisation from quantiles must not divide by zero (Task 2 test).
3. A tied real donor with no cell of a type: its share moves to the donor's other types, composition still equal between Y and X (Task 4 test).
4. γ·P rounding to 0 (P = 25, γ = 0.1 → 2, fine; guard anyway): an altered set with zero switching genes is an error, not a silent null (Task 4 test).
5. A gene already HE in a cell under switch-on, NE under switch-off: unchanged in that cell (Task 4 test).

---

### Task 1: Typed loader

**Files:** Modify `Scripts/benchmark/datasets.R`; Test `tests/testthat/test-datasets-typed.R`

**Interfaces:**
- Produces: `load_dataset_typed(name, data_dir = Sys.getenv("SCGSECA_BENCH_DATA", "~/data"), min_type = 30) -> list(tpm = genes x cells numeric, donor = named chr, type = named chr)`. TPM from counts and exonic lengths (`to_tpm`). Parsers gain an argument `all_types = FALSE`; with TRUE they keep every cell and return `type` (pancreas `inferred_cell_type`, gbm `cell type`, lawlor `cell type`). Cache file `<name>_typed.rds`.

- [ ] Step 1: test `keep_types drops types under min_type and keeps names aligned` on a toy list (helper `keep_types(d, min_type)`), expecting the dropped type absent and `names(donor) == colnames(tpm)`.
- [ ] Step 2: run, expect FAIL (function missing).
- [ ] Step 3: implement `keep_types` and `load_dataset_typed`; existing `load_dataset` unchanged.
- [ ] Step 4: run the file, expect PASS; full suite PASS.
- [ ] Step 5: commit "datasets: typed loader for the per-cell study".

### Task 2: Per-cell mixture classifier

**Files:** Create `Scripts/R/sc_mixture.R`; Test `tests/testthat/test-mixture.R`

**Interfaces:**
- Produces: `em2(x, mu = quantile(x, c(.25, .75)), iter = 500, tol = 1e-8) -> list(mu, sigma, lambda, loglik, post)` (components ordered by mean, post = n x 2); `bic1(x)`, `bic2(fit, n)`; `cell_call(x, nboot = 10, seed = 1) -> list(bimodal = logical, mu = c(m1, m2))`; `classes_mixture_cell(v, ref_mu1, nboot = 10, seed = 1) -> integer vector 0..6` (v = TPM of one cell, named); `classes_mixture(tpm, ref_mu1, cores = 1) -> integer matrix` genes x cells, dimnames kept; `fit_cell(v) -> list(nu, bimodal, mu1, s1, mu2, s2, lambda, mu, s)` (parameters on log2 scale).

- [ ] Step 1: tests:
  - `em2 recovers two well-separated components` (x = c(rnorm(3000, 1, .7), rnorm(2000, 6, 1)), seed 1): |mu - c(1, 6)| < 0.1, |lambda[1] - 0.6| < 0.03.
  - `bic1 uses the 2 log n penalty`: bic1(x) == 2 * log(length(x)) - 2 * sum(dnorm(x, mean(x), sd_mle, log = TRUE)).
  - `cell_call says unimodal for one Gaussian and bimodal for two` (5,000 values each).
  - `cell_call is deterministic for a fixed seed` (two calls identical).
  - `classes follow the legacy rule`: on the two-component sample, values with posterior ≥ 0.8 for comp 1 or below mu1 are 1 (LE); comp 2 posterior ≥ 0.8 or above mu2 → HE split at quartiles into 3..6; others 2 (ME); TPM < 1 → 0.
  - `a unimodal cell is LE below ref_mu1 and ME otherwise`.
  - `few expressed genes or ties do not fail` (30 expressed values; 1,000 values of 4 distinct numbers): returns classes, cell unimodal.
- [ ] Step 2: run, expect FAIL.
- [ ] Step 3: implement. EM on log2(TPM) of expressed genes; filter m1 + s1 < m2 and both λ > 0.1; bootstrap = resample expressed values with replacement, seed + round; retries start from quantile pairs (.25,.75), (.2,.8), (.3,.7), … ; a variance floor of 1e-4.
- [ ] Step 4: run, expect PASS; full suite PASS.
- [ ] Step 5: commit "scGSECA: per-cell mixture classes (legacy rule, known errors fixed)".

### Task 3: Real-cell fits, validation gate and simulator fit

**Files:** Create `Scripts/simulation/percell/fit_percell.R`, `Scripts/simulation/percell/validate_classifier.R`; Test `tests/testthat/test-percell-fit.R`

**Interfaces:**
- Consumes: Task 1, Task 2.
- Produces: `fit_percell(tpm, donor, type, cores = 1) -> list(cells = data.frame(cell, donor, type, nu, bimodal, mu1, s1, mu2, s2, lambda, mu, s), q = type x gene matrix, n = type x gene matrix, pool = chr, ref_mu1 = numeric)`. `q[t, g]` = (HE count + 0.5)/(type cells + 1) over bimodal cells of t, `n[t, g]` = (NE count + 0.5)/(type cells + 1).
- `validate_classifier.R <dataset> <out>`: 300 real cells (seed 20261220), mixtools normalmixEM fits with the same rule → agreement of gene classes (≥ 0.99) and unimodal calls (≥ 0.95), written to `<out>/validation_<dataset>.csv` with a PASS/FAIL column.

- [ ] Step 1: tests on a synthetic 200-gene × 60-cell TPM with two types: `fit_percell returns one row per cell with names matched`, `q and n are in (0, 1)`, `pool keeps genes detected in >= 10% of cells`.
- [ ] Step 2: run, expect FAIL.
- [ ] Step 3: implement fit_percell (uses fit_cell and classes_mixture_cell with ref_mu1 = median mu1 of bimodal cells, computed first); validate_classifier.R (mixtools loaded only in this script).
- [ ] Step 4: run, expect PASS; suite PASS.
- [ ] Step 5: commit "per-cell study: real-cell fits and classifier validation".

### Task 4: Per-cell simulator and cases

**Files:** Create `Scripts/simulation/percell/simulate_percell.R`; Test `tests/testthat/test-percell-sim.R`

**Interfaces:**
- Consumes: Task 3's fit list.
- Produces: `simulate_percell(fit, n_donor, n_cell, switch = NULL, loss_shift = 0, seed) -> list(tpm, donor, cohort, type)`; `switch` = list(genes = chr, dir = named ±1 per gene). `calibrate_loss(fit, target = 0.2, seed = 1) -> numeric`. `make_percell_case(fit, study, P, beta, gamma, loss_shift = 0, n_donor = 6, n_cell = 30, seed, n_sets = 1000) -> list(tpm, counts = tpm, donor, cohort, type, sets, altered, direction, n_sets)`; studies `c("null", "loss_null", "switch", "switch_loss")`. Cells named `d<i>_<Y|X><j>`, real donors ordered by name and cycled.

Simulation per cell, as the spec: draw real cell c' of type t from the tied real donor; NE with probability plogis(qlogis(n[t, g]) + a_c), a_c solved by uniroot so mean NE = nu_c'; bimodal: HE with probability q[t, g] else LE, value from N(mu2, s2) / N(mu1, s1) truncated at log2(1); unimodal: N(mu, s). Switch in X: on → value from the HE component (unimodal: upper half of N(mu, s)); off → LE component (unimodal: lower half) if the gene is not NE. Loss: in X, expressed genes become NE with probability plogis(loss_shift − 4·r) where r is the within-cell rank fraction (0 lowest).

- [ ] Step 1: tests (small synthetic fit):
  - `null cohorts have equal type composition per donor`.
  - `switch-on raises altered genes in X only, the same genes in every X cell` (Y means unchanged within MC error; every X cell has altered on-genes non-NE).
  - `switch-off leaves NE genes NE`.
  - `a switching subset of zero genes is an error`.
  - `more simulated donors than real ones cycle over real donors`.
  - `a tied donor without a type moves that share to its other types`.
  - `calibrate_loss gives a 20% drop of median detected genes in X` (±0.02).
  - `make_percell_case caps altered genes at 10% of the pool and records n_sets`.
- [ ] Step 2: run, expect FAIL.
- [ ] Step 3: implement.
- [ ] Step 4: run, expect PASS; suite PASS.
- [ ] Step 5: commit "per-cell study: simulator and cases".

### Task 5: Realism gate (on cgb-tower)

**Files:** Create `Scripts/simulation/percell/realism_percell.R`

**Interfaces:** Consumes Tasks 1–4. Produces `Results/percell/fit_<ds>.rds`, `Results/percell/realism.csv` (per dataset: unimodal share real/sim, medians of mu1 mu2 s1 s2 lambda real/sim, median detected genes real/sim, min per-type cor(q_real, q_sim), PASS per criterion), `Results/percell/loss_<ds>.rds`.

- [ ] Step 1: run `validate_classifier.R` for the three datasets. Expected: PASS rows; if FAIL, fix Task 2 test-first and rerun.
- [ ] Step 2: run the realism script. Expected: PASS for each criterion of the spec (unimodal share ±5 pp; medians ±10 %, μ ±0.25; detected ±10 %; q correlation ≥ 0.9). A failing dataset is fixed and rechecked, or dropped and recorded — before Task 6.
- [ ] Step 3: commit scripts and realism.csv.

### Task 6: Runner, metrics and verdict

**Files:** Create `Scripts/simulation/percell/run_percell.R`, `Scripts/simulation/percell/summarize_percell.R`; Modify `Scripts/simulation/metrics.R` (add `percell_grid()`); Test `tests/testthat/test-percell-run.R`

**Interfaces:**
- Consumes: `sim_metrics(p, case, shift)` (existing), `score_test`, `ucell_contrib`, `aucell_contrib`, `scgseca`, Tasks 2–4.
- Produces: `percell_grid() -> data.frame(study, P, beta, gamma, n_donor, n_cell, seed)` with seed offsets null 7000, loss_null 8000, switch 9000, switch_loss 10000; `PERCELL_METHODS` list of f(case, ref_mu1) → named p (scgseca returns attr "result"); CLI `run_percell.R --fit --dataset --out [--cores --rows]` appending per batch and skipping done keys; `summarize_percell.R <results.csv> <summary.md>` applying the verdict (calibration ≤ 0.075 in every null and loss-null cell; margin ≥ 0.10 in every dataset that passed the realism gate, at least two).

- [ ] Step 1: tests: `percell_grid has the spec's rows` (count = 2 studies × 2 P × 2 β × 3 γ × 3 seeds = 72, plus nulls 2 studies × (2 P × 10 seeds + 4 size cells at P = 25 × 10 seeds) = 120; 192 per dataset); `PERCELL_METHODS return p for every set, named`; `the verdict needs two realism-passing datasets` (toy results).
- [ ] Step 2: FAIL. Step 3: implement. Step 4: PASS; suite PASS.
- [ ] Step 5: commit "per-cell study: runner and pre-stated verdict".

### Task 7: Pilot, full run, figure (on cgb-tower)

**Files:** Create `Scripts/figures/percell_figure.py`

- [ ] Step 1: pilot: one case per study per dataset; report seconds per case and projected total.
- [ ] Step 2: full run; verify rows = 192 × 3 datasets × 3 methods = 1,728, no duplicate keys, no NA fpr.
- [ ] Step 3: summary.md with the verdict.
- [ ] Step 4: figure in the GSECA-style layout of simulation_figure.py: (a) real vs simulated per-cell densities and unimodal share, (b) false-positive boxes vs α = 0.05, (c) power vs γ (equal detection | detection loss), (d) overall power/F1, (e) direction; render check clean.
- [ ] Step 5: commit, push, record results in the spec.

# scGSECA on simulated data (GSECA-style) — design

Date: 2026-12-13 (amended the same day, before any run: type I error definition; set count when the
gene pool is too small). Decided by Matteo Cereda: approach A (parametric simulation, as in GSECA, Lauria et al.
NAR 2020), "remember the sparsity confounder of Smart-seq". Supplementary to the confirmatory benchmark;
it does not reopen the go/no-go verdict (no-go by 0.004 on Lawlor power, spec 2026-12-11).

## Intent

Reviewers will set scGSECA against the GSECA paper, which benchmarked on negative-binomial simulations
over a grid of altered-set fraction (β), altered-gene fraction within a set (γ), set size (P), a fold-change
study and a dispersion (heterogeneity) study, reporting type I error, power and F1. This adds the same kind
of evidence for scGSECA, on simulated single cells with Smart-seq-like sparsity and donor structure, next
to the existing semi-synthetic benchmark (real cells, binomial thinning), which stays the main evidence.

## Goals

- A simulator of Smart-seq read counts whose parameters are fitted to each of the three benchmark datasets
  (pancreas GSE81547, gbm GSE84465, lawlor GSE86469): per-gene mean and dispersion, cell library sizes,
  mean-dependent dropout, and donor-to-donor variation.
- A realism check: simulated vs real, per dataset (zero fraction vs mean, genes detected per cell, library
  size, tie fraction of expressed values). Shown as a supplementary panel.
- Four studies on the GSECA grid, run through the existing methods (scgseca, ucell_set, aucell_set,
  fry_mixed; equal permutations via n_perm_for):
  1. **Null** — no change; type I error.
  2. **Sparsity null** — no change in expression; cohort X detects fewer genes (stronger dropout and/or
     lower library size). This is the Smart-seq confounder: rank positions of every expressed gene move.
  3. **Fold-change study** — altered genes change mean by fc, half of the altered sets up, half down.
  4. **Dispersion study** — altered genes keep their mean (fc 1, 1.1, 1.25) but vary more across cohort-X
     cells (heterogeneity), as GSECA's D.
  Each of 3 and 4 is also run with the sparsity shift of study 2 added ("confounded" arm).
- A supplementary figure: type I error (null, sparsity null), power and F1 per study and grid cell.

## Non-goals

- New competitors (GSVA, ssGSEA, PLAGE, z-score, Globaltest, ROAST): GSECA's bulk competitors are
  sample-level; UCell/AUCell/fry are their single-cell counterparts already validated against the packages.
- 10x/UMI simulation (scGSECA refuses UMI input).
- Between-donor contrasts (unsupported by scGSECA).
- Changing the method, its bands, or the go/no-go verdict.

## Anti-goals

- A simulator tuned until scGSECA wins. Simulator parameters are fitted to data by a rule fixed here, before
  any method is run on simulated data, and are not changed after results are seen.
- Ignoring sparsity: a simulation with plain negative-binomial zeros would understate Smart-seq dropout and
  hide the confounder the method is most exposed to.

## Approaches considered

- **A. Parametric NB + dropout + donor effects, fitted to the three datasets (chosen).** Matches GSECA's
  design; full control over each factor; cheap. Cost: no gene-gene correlation within cells.
- B. SPARSim (old `Scripts/R/simData_scGSECA_config.R`). More realistic zeros, but no donor structure,
  installed from GitLab only, and the old script was never finished. Rejected by Matteo after discussion.
- C. GSECA grid on the real-cell thinning benchmark. Most realistic, but not "simulated data", and altering
  25% of 1,000 sets distorts every cell.

## The simulator (fixed rule; amended before any method ran on simulated data)

For dataset d, from its read counts (genes with ≥ 3 cells with counts > 0), a two-part Smart-seq model:
- Detected counts: per gene, mean and NB dispersion from the moments of the positive counts (zero-truncated
  NB), at the mean library size; dispersion loess-trended on log mean, floor 0.01. μ_g is the per-million
  composition before dropout; library sizes are taken before dropout.
- Dropout: gene-specific, P(drop)_{g,c} = plogis(ℓ_g + e_c), ℓ_g the logit of the gene's share of
  NB-positive counts that are missing (clipped to [0.001, 0.999]); e_c ~ N(0, τ²) a per-cell capture
  offset (Smart-seq cells differ widely in genes detected). Gene-specific because Smart-seq zeros are largely
  on/off expression, not a function of the mean: a mean-dependent logistic came out flat (k ≈ 0.05) and gave
  the top expression decile 72% zeros against 43% real (pancreas).
- τ and a common logit shift are set by bisection so that simulated cells (real number of donors, about
  half the real cells per donor in each cohort) match the real median and IQR of detected genes per cell.
- Sparsity shift: the X cells' dropout logit is raised by the amount that lowers their median detected
  genes by 20%.
- Donors: each donor's per-gene log-mean offset ~ N(0, σ_d²), σ_d from the between-donor variance of
  log pseudobulk means minus sampling variance, floor 0.05.
- TPM: counts divided by the gene's length, scaled to 1e6 (as `to_tpm`).

Why amended: the first fit (moments over all counts) gave dispersions of ~20 (edgeR's trend agreed, 4–100),
because dropout zeros and capture differences inflate the variance; the dropout curve then came out flat
(pancreas, gbm: k ≈ 0), highly expressed genes got too many zeros (top decile 43% vs 31% real), and the
spread of detected genes per cell was far too narrow (pancreas IQR 2,669–2,908 vs 2,352–3,728 real).
Moment matching to the real detected-gene distribution is a fit to the data, done before any method runs.

Realism check: zero fraction by mean decile, detected genes per cell, library size and tie fraction,
simulated vs real, reported as they come.

## Design of a simulated case

- Main grid: 6 donors, 30 cells per cohort per donor, cohorts Y and X inside every donor.
  Size sweep (nulls and the fold-change study at fc 2 only): donors ∈ {4, 8} × cells per cohort per donor ∈ {15, 50}.
- 1,000 gene sets of size P ∈ {25, 100} drawn from genes detected in ≥ 10% of the real cells and present in
  the length table; a fraction β ∈ {0.05, 0.25} altered. Altered genes are capped at 10% of the pool
  (about GSECA's bulk share): where β·N·γ·P > 0.1·pool, N is lowered to floor(0.1·pool / (β γ P)) and β kept;
  within an altered set a fraction γ ∈ {0.25, 0.5} of genes altered; altered genes are not shared between
  altered sets (as in GSECA's generator).
- Fold-change study: m = fc ∈ {1.5, 2, 3} (up sets) or 1/fc (down sets) in every cohort-X cell.
- Dispersion study (GSECA's D): in cohort-X cells the altered genes' NB dispersion is multiplied by
  D_s ∈ {1.5, 3, 10} (size = 1/(D_s φ_g)), mean multiplied by fc_d ∈ {1, 1.25}. Mean-preserving at fc_d = 1.
- Sparsity shift (study 2 and confounded arms): cohort X has x0 shifted so that its median detected genes
  per cell is 20% lower than cohort Y's; the shift is found once per fit by bisection on simulated nulls.
- Replicates: 10 seeds per null grid cell, 5 otherwise; seeds fixed in the plan.
- Size of the run, per fit: nulls (null and sparsity null) 2 × P 2 × 5 sizes (main + 4 sweep) × 10 = 200;
  fold-change 3 fc × 8 (P × β × γ) × 5 = 120, plus its confounded arm 120; size sweep at fc 2: 8 × 4 × 5 = 160;
  dispersion 3 D_s × 2 fc_d × 8 × 5 = 240, plus its confounded arm 240. 1,080 cases per fit, 3,240 in all.

## Metrics

Type I error: fraction of unaltered sets with p ≤ 0.05 (nominal, as in the confirmatory benchmark's 7.5%
rule; BH on an all-null case calls almost nothing for any method). At FDR ≤ 0.05: power (called among
altered), precision, F1, and direction (sign of `shift` agrees with the set's up/down, fold-change study).

## Pre-stated reading (fixed before any simulated run)

The simulation is descriptive and supplementary. What the paper may claim from it:
1. Calibration holds if scGSECA's type I error is ≤ 7.5% in every null and sparsity-null grid cell, all
   three fits. Any cell above it is reported as a limitation.
2. "scGSECA is more sensitive to heterogeneity" may be claimed only if, in the dispersion study, its power
   exceeds max(ucell_set, aucell_set) by ≥ 0.10 averaged over the grid, in all three fits.
3. Fold-change power and F1 are reported as they come, without a claim of superiority unless 2's margin
   rule is met there as well.

## Constraints

- Branch sc-gseca-v2; push only to that branch. Compute on cgb-tower.
- No suppressWarnings around statistical calls; no installs at load time; match genes, cells, donors by
  name; equal permutation counts across methods.
- Compute budget: ≤ 24 h on cgb-tower (8 cores) for the whole grid. A pilot times one case per study first;
  if the grid would exceed the budget, first cut replicates of non-null studies to 3, then drop the size
  sweep's fold-change arm, and say so in the results. Null replicates are never cut.

## Left to the builder

Code layout under `Scripts/simulation/`; how the loess and logistic fits are coded; caching of fitted
parameters per dataset; the figure's layout (it follows the existing benchmark figures' style).

## Amendment after the pilot (2026-12-13, decided by Matteo Cereda, before the full run)

The pilot (pancreas, largest case per study) took ~20 min for a 1,000-set case: the full grid needed ~60 h
(~35 h after the cut rule), over the 24 h budget; and the earlier set cap let altered genes reach half the
pool (4,150 of 8,293), so every gene's rank moved and unaltered sets were called (dispersion: 55% for
scGSECA, 100% for UCell). Decision: keep 1,000 sets; cap altered genes at 10% of the pool; non-null studies
3 seeds; the fold-change size sweep dropped. 632 cases per fit, 1,896 in all (~30 h); budget raised
accordingly. Nulls keep 10 seeds and the size sweep. Pilot rows are not part of the results.

## Results (recorded 2026-12-16, after the full run; nothing above was changed)

Full grid: 7,584 rows (3 datasets × 632 cases × 4 methods), 0 duplicates, 0 missing fpr.
Outputs on cgb-tower in `Results/simulation/` (results.csv, summary.md, params/, realism.csv) and in
`Claude outputs/2026-12-11_scgseca-figures/simulation/` on Matteo's Mac; regenerable with
`run_simulation.R` from the fitted params and the per-study seeds.

Pre-stated reading:
1. Calibration holds. scGSECA mean type I error 0.045–0.047 (null) and 0.048–0.051 (20 % sparsity shift).
   fry (pseudobulk) is anti-conservative: 0.11–0.12 null, 0.26–0.97 under the sparsity shift.
2. Heterogeneity claim fails. Dispersion power margin over max(UCell, AUCell): GBM −0.236, Lawlor +0.049,
   pancreas −0.027 (needs ≥ +0.10 in all three). Not to be claimed.
3. Fold change (descriptive): scGSECA power is at or below UCell's in every dataset. Main grid, no sparsity
   shift, fc 1.5 / 2 / 3: scGSECA pancreas 0.26 / 0.57 / 0.74 vs UCell 0.35 / 0.62 / 0.75; GBM 0.13 / 0.37 / 0.58
   vs 0.16 / 0.38 / 0.65; Lawlor 0.20 / 0.31 / 0.42 vs 0.37 / 0.56 / 0.60.
   (Corrected 2026-12-16: the first summary dropped the 2,121 cases in which a method called nothing, because
   F1 was NA there, which inflated power at low fold change. F1 is now 0 when nothing true is called.
   Verdicts 1 and 2 and the figure were not affected.)

Notes on the design as run: the 10 % cap on altered genes lowers the total number of sets, not only the
altered ones, so a case holds between 48 and 1,000 sets (12 to 196 altered) by dataset, P, β and γ; the same
three seeds are reused across the grid cells of a study, so cells are not independent replicates; direction is
the mean over cases of each case's share, unweighted by the number of calls.

Limitation found (not pre-stated, reported as found): the sign of `shift` (mean class, class 0 counted)
follows detection rate. Right direction in 0.95–0.98 of called sets without the sparsity shift, but in
0.58 (GBM), 0.22 (Lawlor), 0.58 (pancreas) with it. Check case (pancreas, fc 2, seed 5001): with the shift
every set's mean shift falls by about 0.2 (unaltered −0.01 → −0.21; up-regulated +0.09 → −0.12), because
cohort X's mean class drops 0.79 → 0.66. The test is calibrated; only the reported direction is confounded.
A detection-adjusted direction (e.g. shift among expressed genes only, or shift minus the median shift of
all sets) is the obvious fix and would need its own test before use.

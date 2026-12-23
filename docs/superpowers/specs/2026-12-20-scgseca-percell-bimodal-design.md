# scGSECA, per-cell bimodal simulation study — design

Date: 2026-12-20. Decided by Matteo Cereda in conversation the same day. Pre-registered: the pass/fail
rule below is fixed before any method is run on simulated data, and is not changed after results are seen.

## Intent

The parametric benchmark (spec 2026-12-13) found scGSECA's power at or below UCell's everywhere. That
simulation altered genes by a fold change or a dispersion factor, i.e. a gene model. GSECA's premise is a
**cell model**: within a single cell, gene expression levels form two classes, a low class of mostly
non-functional transcripts and a high class with active chromatin (Hebenstreit, ..., Teichmann, Mol Syst
Biol 2011, doi:10.1038/msb.2011.28). A process is altered when its genes **switch class within the cell**,
not when they move by a fold change. This study gives scGSECA one fair test on that ground, using the
original per-cell mixture classes, before the paper's claim is fixed. If it fails, the paper takes the
modest framing (calibrated, interpretable, no power advantage).

## Goals

- A simulator in which **everything is per cell**: each simulated cell has its own two-component
  distribution of log expression, with parameters taken from mixture fits on real cells of the same type.
- Gene identity across cells enters only through **cell type**: cells of one type share how often each
  gene sits in the high component. No gene-level mean, dispersion or fold change anywhere.
- scGSECA tested with the **original per-cell mixture classes** (Scripts/legacy/scGSECA_bimodal_config.R),
  against UCell and AUCell under the same donor-aware permutation test and permutation count.
- A realism check that must pass before any method runs.
- One pre-stated verdict.

## Non-goals

- No change to the existing benchmarks, their results or the current rank-band scGSECA.
- No spatial information (the datasets are Smart-seq, no coordinates).
- No composition-shift scenario (Y and X have the same cell-type mix); a later check, not this run.
- fry (pseudobulk) is not run: the simulator produces per-cell log expression, not read counts, and fry is
  not part of the verdict. (Builder's call; see "Calls made".)

## Anti-goals (would make the study worthless even if it runs)

- Tuning the simulator, the grid or the rule after seeing any method's result.
- A simulator whose cells are not bimodal the way real cells are (the realism gate exists for this).
- An altered-set effect that is a fold change in disguise (e.g. multiplying values) rather than a class switch.
- Cohorts that differ in cell-type composition, which would let composition pose as an altered process.

## Data

Three Smart-seq datasets already used: pancreas (Enge, GSE81547), glioblastoma (Darmanis, GSE84465),
islets (Lawlor, GSE86469), as TPM with donor labels. Cell types: the published annotations of each
dataset; where an annotation is missing in our copy, Leiden communities on the standard log-TPM / PCA /
kNN graph (resolution chosen once, before simulation, so that every community has ≥ 30 cells; recorded).
Types with fewer than 30 cells are dropped from fitting and simulation. All remaining types are used, in
the dataset's proportions. Gene pool: genes detected (TPM ≥ 1) in ≥ 10 % of the cells of the used types.

## Approaches considered

- **A. Port the original exactly** (mixtools::normalmixEM in every cell, as the lab code). Faithful, but
  slow (~700k per-cell fits, ~9–10 h on cgb-tower) and EM's random start and failures (tryCatch → NA) make
  runs hard to reproduce and to test.
- **B. Reimplement the rule** as a small deterministic, vectorised two-component EM in base R with the same
  BIC choice, posterior cut-off and seven classes. Fast, seeded, testable; risk of a subtle departure.
- **C. B, validated against A** (chosen by Matteo). mixtools fits the real cells (they also feed the
  simulator); on those same cells B must reproduce A's gene classes before B classifies any simulated cell.

## The classifier under test (per cell)

Ported from the legacy per-cell procedure (Scripts/legacy/scPreprocessing_config.R, scGSECA_bimodal_config.R)
**with its known errors fixed** (Matteo, 2026-12-20, option b): the legacy code is the authority wherever
this text is silent, except for the three fixes listed here.

Fixes: (i) the one-component BIC uses the real penalty, 2·log(n_expressed), not `2*log(length(mixM$n))`
(= 0); (ii) unimodal cells are not given "HE" classes by 16 % bins (the README records that this reversed
the biology): a unimodal cell's expressed genes are all one component, classed LE if the cell's single mean
lies below the dataset's median μ1 of bimodal cells, else ME (Builder's call, recorded); (iii) EM is
deterministic (initialised from quantiles, seeded), so a failed fit is an error, not a silent NA.

Kept from the legacy procedure: the unimodal/bimodal call by majority vote over bootstrap rounds
(nboot = 10, Builder's call: the legacy default is not recorded in the repository), each two-component fit
retried until it passes the legacy filter (m1 + s1 < m2 and both λ > 0.1; at most 10 tries, else that
round votes unimodal), and the final bimodal fit initialised from the vote's mean m1, m2.

1. Values ≤ the NE threshold (TPM < 1, as in the legacy preprocessing `data[data<1] = 0`) are NE (class 0).
2. log2 of the expressed values; fit Gaussian mixtures with 1 and 2 components; choose by BIC as the
   legacy `mix_BIC`.
3. Bimodal cell: posterior ≥ 0.8 for component 1 → LE, for component 2 → HE; values below mean1 → LE,
   above mean2 → HE; the rest ME (`assignToComp2`). HE is split at its quartiles into HE1–HE4
   (`setExpressionClass7_bimodals`). Classes NE, LE, ME, HE1, HE2, HE3, HE4 = 0..6.
4. Unimodal cell: see fix (ii) above.
5. The set statistic and test are scGSECA's existing ones (per-class G-test, Fisher's method → logAS,
   p = max(p_label, p_set), BH), fed with these seven classes instead of the rank bands.

**Validation gate (C):** on 300 randomly drawn real cells per dataset (fixed seed), B's class per gene
agrees with A's for ≥ 99 % of expressed genes, and B's unimodal/bimodal call agrees for ≥ 95 % of cells.
If not, fix B (test-first) until it does; the gate is reported in the results.

## Simulator (per cell)

Fitting, on real cells, once, before any method runs:
- Per real cell c (type t, donor d): NE fraction ν_c, unimodal/bimodal call, and mixture parameters
  θ_c = (μ1, σ1, μ2, σ2, λ) (or (μ, σ) if unimodal), from mixtools (A).
- Per type t and gene g: q_tg = share of type-t cells in which g is HE, and n_tg = share in which g is NE,
  with a pseudo-count so that no probability is exactly 0 or 1 (Builder's call: add 0.5 to counts).

Simulating one cell of type t in donor d:
1. Draw a real cell c' of type t from the real donor that simulated donor d is tied to, and take its θ
   and ν (so parameter correlations within a cell are kept). Each simulated donor is tied to one real donor;
   when there are more simulated donors than real ones they cycle over the real donors (stated in the
   methods); never a fallback to "any donor". If the tied real donor has no cell of type t, the type's
   share for that simulated donor is moved to the donor's other types.
2. For every gene: NE with probability n_tg rescaled so that the cell's NE fraction matches ν_c'
   (Builder's call: logit shift solved per cell); otherwise HE with probability q_tg (bimodal cells only),
   else LE.
3. A non-NE gene's log2 value is drawn from its component N(μ, σ) of that cell, truncated below at the
   NE threshold.

**Cohorts:** each donor has n_cell Y and n_cell X cells with the same cell-type composition (drawn once per
donor from the dataset's type frequencies).

**Altered process** (in every X cell, none in Y): for an altered set, a fixed subset of round(γ·P) of its
genes, chosen once per set, switch class in every X cell (Matteo, option a). γ counts all genes of the set;
a gene already in the target class in a given cell does not change there.
- Switch on: the gene's value is drawn from that cell's HE component (from NE or LE).
- Switch off: the gene's value is drawn from that cell's LE component (if it was HE); an NE gene stays NE.
- In a unimodal X cell, switch on draws from the upper half of its single component, switch off from the
  lower half (Builder's call: the only per-cell analogue of the two classes).
Half the altered sets switch on, half off (direction recorded for the direction metric).

**Detection-loss variant** (the Smart-seq confounder): in X cells only, extra expressed genes become NE
with a probability that rises as the gene's within-cell value falls (logistic in within-cell rank), the
logistic shift solved once per dataset so that X cells' median detected genes drop by 20 %.

## Realism gate (must pass before any method runs)

For each dataset, fit the mixture on as many simulated cells as the real dataset has (amended 2026-12-22,
before any method ran: 500 cells left small types with ~20 cells) and compare with the real cells:
- share of unimodal cells within 5 percentage points of the real share;
- medians of μ1, μ2, σ1, σ2, λ within 10 % of the real medians (λ, σ: relative; μ: on the log2 scale,
  absolute 0.25);
- median detected genes per cell within 10 %;
- per type with ≥ 100 real cells, the correlation between real and simulated q_tg ≥ 0.9 (amended 2026-12-22, as
  above: q cannot correlate in types of a few dozen cells).

Amendment 2026-12-22 (first gate failed on all datasets, no method run): q_tg is the mean posterior of the
high component over the type's expressing bimodal cells (was the share of hard HE classes, which put ME
genes in the low component); components are simulated from parameters chosen so that their truncation at
log2(1) has the fitted mean and sd.
If a dataset fails, it is fixed and re-checked before any method runs; if it cannot be fixed, it is dropped
and reported as dropped. A figure panel shows real vs simulated per-cell densities and parameter
distributions.

## Grid

- Main: 6 donors × 30 cells per cohort; set size P ∈ {25, 100}; altered-set share β ∈ {0.05, 0.25};
  switching share γ ∈ {0.1, 0.25, 0.5}; 3 seeds; equal detection and detection-loss variant.
- Nulls (β = 0): equal detection and detection loss; 10 seeds; plus the size sweep n_donor ∈ {4, 8} ×
  n_cell ∈ {15, 50}.
- 1,000 sets per case; altered genes capped at 10 % of the gene pool (as before, reducing the number of
  sets; the real number per case is recorded).
- Seeds offset per study; fixed before running.
- Methods: scGSECA (mixture classes), UCell, AUCell. Equal permutation counts: max(1000, 20 × sets).

## Metrics

As spec 2026-12-13: type I error (unaltered sets with p ≤ 0.05); power, precision, F1 at BH FDR ≤ 0.05
(F1 = 0 when nothing true is called); direction (share of called altered sets whose shift sign matches).

## Pre-stated verdict

1. Calibration: scGSECA's mean type I error ≤ 0.075 in every null and detection-loss-null grid cell.
2. Claim of a power advantage: in the equal-detection main grid, scGSECA's mean power minus
   max(UCell, AUCell) ≥ 0.10, averaged over the grid, in every dataset that passed the realism gate (at
   least two must pass for the claim to be made).
3. Detection-loss results, F1 and direction are reported as they come.
Both outcomes are reported. If (2) fails, the paper takes the modest framing.

## Compute

cgb-tower, R env prj-p-ktlb2yz6zncs-r (add mixtools). Pilot first (one case per study per dataset) to time
it; full run only after the pilot, with the time stated.

## Decisions by Matteo (2026-12-20)

Classifier: legacy procedure with known errors fixed (option b). Switching: fixed genes per set, in every
X cell (option a). "Implement with your choices" for the remaining calls.

## Calls made (Matteo can overturn any)

fry dropped; pseudo-count 0.5 in q_tg and n_tg; per-cell NE logit shift; donor-to-real-donor mapping;
unimodal-cell switching rule; switch off leaves NE genes NE; Leiden resolution fixed once if labels are
missing; realism thresholds; ≥ 2 datasets for the claim.

## Left to the builder

File layout (follow Scripts/simulation/ and Scripts/R/), EM implementation details (initialisation from
quantiles, convergence tolerance), parallelism, caching of real-cell fits.

## Results (2026-12-23)

Realism gate: Lawlor passed on every criterion. Pancreas and GBM failed and were dropped; in both, the
two-component split is unstable (a cell simulated from its own parameters refits both means within 0.25 in
44 % and 56 % of cells, against 100 % in Lawlor). One passing dataset cannot support the advantage claim,
whatever it shows. fry was not run.

Lawlor: 192 cases x 3 methods = 576 rows, no duplicates, no missing type I error. Verdict: **calibrated TRUE,
advantage FALSE.**

| | scGSECA (mixture) | UCell | AUCell |
|---|---|---|---|
| Type I error, equal detection | 0.041 (max grid cell 0.048) | 0.040 | 0.042 |
| Type I error, 20 % fewer genes in X | 0.049 (max 0.053) | 0.041 | 0.042 |
| Power, equal detection (36 cases) | 0.619 | 0.607 | 0.512 |
| Power, 20 % fewer genes in X (36 cases) | 0.542 | 0.622 | 0.516 |

Paired by case, scGSECA minus UCell: +0.011 (SE 0.018 over 3 seeds; 7 wins, 23 ties, 6 losses) with equal detection,
-0.080 (SE 0.030 over 3 seeds, negative in each; 4 wins, 15 ties, 17 losses) with detection loss. Direction is right in every detected set
with equal detection; with detection loss it is wrong in every detected set at gamma = 0.1 (6 cases), and
right in 99-100 % at gamma >= 0.25. Many grid cells sit at zero or full power, so the grid separates methods
mainly at P = 25, gamma = 0.25 and P = 100, gamma = 0.1.

Consequence, as pre-stated: the paper takes the modest framing. Figure: Scripts/figures/percell_figure.py.

Corrections after the independent review (2026-12-23; the verdict is unchanged):

- Standard errors. The 12 P x beta x gamma settings reuse the same 3 seeds, hence the same cells. The unit of
  replication is the seed; the first version of this section gave SEs over 36 cases (0.010, 0.021). The error
  bars of figure panel c show variation across settings and seeds, not sampling error.
- Direction. The wrong sign at gamma = 0.1 with detection loss comes from the definition of `shift`: the mean
  class counts not-expressed as 0 and no background is subtracted, so losing genes in X lowers the shift of
  every set. In the reviewer's partial, approximate re-run (24 informative cases) unaltered sets had a median
  shift of -0.30 under loss, and subtracting the median shift of all sets made the sign right in 22 of 22
  detected sets at gamma = 0.1, P = 100. This is post hoc. UCell's sign was right in all its detected loss sets
  there. Direction for UCell and AUCell was not recorded in the full run.
- On and off sets (same partial re-run, exploratory): the overall tie hides different profiles. With equal
  detection, P = 25, gamma = 0.25: scGSECA 0.34 on / 0.66 off, UCell 0.68 on / 0.23 off.
- Model fit. In all 45 Lawlor cells checked, BIC preferred three components over two (median difference 207);
  pancreas 73 %, GBM 53 %. Passing the realism gate shows that the simulator reproduces the two-component fit,
  not that two components describe the cells best. Generating parameters were calibrated so that the same EM
  refit returns the fitted values (gen_params, added 2026-12-22 before any method ran), so agreement on means
  and SDs is partly by construction.
- Validation reference (changed before any method ran): mixtools' fit is the best of six starts.
- Achieved sizes. The loss is calibrated without a switch; with one, X loses 16-17 % of detected genes in the
  cases re-run. "10 %" of a 25-gene set is 2 genes (8 %).
- Room for the criterion. 23 of 36 equal-detection cases tie, so an average margin of 0.10 would have needed
  about 0.28 in the other 13.

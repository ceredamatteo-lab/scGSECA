# scGSECA with quantile classes — design and pre-stated confirmation

Date: 2026-12-11. Decided by Matteo Cereda: approach A ("quantile classes become the method", "start with smart-seq").
Fixed before any confirmatory run; commit this file before running Task 4.

## Intent

The go/no-go run (spec 2026-12-10) failed on power: the two-component mixture lost power, while the same
pipeline with per-cell quantile classes passed the power rule on both datasets (exploratory, seeds 1-5).
scGSECA becomes a fixed quantile discretization of each cell's expression profile. Because the switch was
chosen after seeing seeds 1-5, it is confirmed on new seeds and on a dataset never used before.

## Goals

- `assign_classes()` gives each cell six classes from fixed per-cell quantile bands of its expressed genes.
- A confirmatory benchmark with the rule below, on seeds 6-15 and three Smart-seq datasets.

## Non-goals

- 10x / UMI data (a later step). The input check for full-length TPM stays.
- Tuning the bands. They are the ones fixed in the 2026-12-10 plan and are not changed.
- Part B of the earlier plan (EC map, CLI, legacy retirement).

## Anti-goals

- Reporting seeds 1-5 as confirmation: they are exploratory only.
- Changing any threshold of the rule after a confirmatory result is seen.

## Method

- Per cell, expressed genes (TPM > 0) are ranked (ties: average), position (rank - 0.5)/n_expressed.
- Bands: [0, .16) LE, [.16, .32) ME, [.32, .48) HE1, [.48, .64) HE2, [.64, .80) HE3, [.80, 1] HE4.
  Not expressed = 0, never tested. Class names stay LE…HE4 for continuity with GSECA.
- Every cell gets classes: no mixture, no unfitted cells, no mixtools dependency.
- The tie check stays: a median cell with > 5% of expressed values equal is refused (raw/UMI counts).
- Association score, p_label, p_set, max, BH: unchanged.
- New output column `shift`: mean class (0-6, with 0 = not expressed counted) of the set's gene-cell pairs
  in X minus in Y. Negative = the set is lower in X.

## Confirmation (pre-stated)

- Datasets: pancreas (GSE81547 alpha), gbm (GSE84465 immune), lawlor (GSE86469 beta cells, C1/SMARTer,
  RSEM expected counts rounded, the 5 donors with >= 20 beta cells). 40 cells per donor at most.
- Seeds 6-15 (10 per dataset); same grid (null, depth; uniform, cells, both x lfc 0.25/0.5/1; sizes 25, 100).
- Methods: scgseca (quantile), ucell, aucell, ucell_set, aucell_set, fry_mixed; all with the same number of
  permutations.
- Go, on every dataset:
  1. calibrated: scgseca FPR (unaltered sets at p <= 0.05) <= 7.5% in "null" and in "depth";
  2. power: scgseca mean power over uniform/cells/both >= max(ucell_set, aucell_set) - 0.10;
  3. direction: in "uniform", pooled over all altered sets found at FDR <= 0.05, >= 90% have shift < 0.
- The old direction rule (LE up and HE4 down) and mixture results are reported as exploratory only.

## Left to the builder

File layout, tests, the loader details for GSE86469.

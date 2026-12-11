# scGSECA go/no-go benchmark

Results from `Results/benchmark/results.csv`: 5 seeds per dataset; datasets pancreas, gbm.

## Decision

- Calibrated (FPR ≤ 7.5% in null and depth, both datasets): **yes**
- Power (≥ best of ucell_set / aucell_set − 0.10, both datasets): **no**
- Direction (≥ 0.9 of found uniform sets have LE up and HE4 down): **no**
- **GO: no**

| dataset | fpr_null | fpr_depth | power_scgseca | power_best_same_null | power_ucell | power_aucell | direction | calibrated | power_ok | direction_ok |
|---|---|---|---|---|---|---|---|---|---|---|
| gbm | 1.9% | 4.4% | 17.4% | 25.9% | 21.1% | 31.1% | 64.3% | TRUE | TRUE | FALSE |
| pancreas | 2.2% | 4.0% | 28.1% | 46.6% | 49.3% | 54.7% | 75.1% | TRUE | FALSE | FALSE |

## False positive rate (FDR < 0.05 among unaltered sets)

| dataset | method | both | cells | depth | null | uniform |
|---|---|---|---|---|---|---|
| gbm | aucell | 5.5% | 8.1% | 5.0% | 5.2% | 13.7% |
| gbm | aucell_set | 3.3% | 6.5% | 3.8% | 4.2% | 9.9% |
| gbm | fry_mixed | 8.9% | 9.0% | 9.6% | 8.9% | 9.1% |
| gbm | scgseca | 2.2% | 2.1% | 4.4% | 1.9% | 3.6% |
| gbm | scgseca_quantile | 3.0% | 3.1% | 3.3% | 3.5% | 5.0% |
| gbm | ucell | 4.0% | 6.1% | 4.3% | 3.7% | 8.5% |
| gbm | ucell_set | 3.2% | 5.3% | 3.5% | 3.2% | 7.4% |
| pancreas | aucell | 4.7% | 8.1% | 5.1% | 4.8% | 18.7% |
| pancreas | aucell_set | 2.6% | 5.6% | 4.4% | 3.9% | 8.9% |
| pancreas | fry_mixed | 2.7% | 2.7% | 3.0% | 2.7% | 2.9% |
| pancreas | scgseca | 2.7% | 3.0% | 4.0% | 2.2% | 4.8% |
| pancreas | scgseca_quantile | 3.4% | 4.9% | 5.1% | 4.6% | 6.4% |
| pancreas | ucell | 5.4% | 8.8% | 5.1% | 4.8% | 16.9% |
| pancreas | ucell_set | 3.6% | 6.8% | 4.4% | 4.3% | 11.5% |

## Power (share of altered sets found at FDR < 0.05)

| dataset | method | both lfc 0.25 | both lfc 0.5 | both lfc 1 | cells lfc 0.25 | cells lfc 0.5 | cells lfc 1 | uniform lfc 0.25 | uniform lfc 0.5 | uniform lfc 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| gbm | aucell | 0.0% | 0.0% | 4.0% | 0.0% | 28.0% | 50.0% | 20.0% | 78.0% | 100.0% |
| gbm | aucell_set | 0.0% | 0.0% | 0.0% | 0.0% | 25.0% | 48.0% | 5.0% | 60.0% | 95.0% |
| gbm | fry_mixed | 2.0% | 6.0% | 81.0% | 2.0% | 3.0% | 4.0% | 3.0% | 7.0% | 72.0% |
| gbm | scgseca | 0.0% | 0.0% | 1.0% | 0.0% | 2.0% | 31.0% | 0.0% | 28.0% | 95.0% |
| gbm | scgseca_quantile | 0.0% | 0.0% | 1.0% | 0.0% | 4.0% | 40.0% | 0.0% | 47.0% | 94.0% |
| gbm | ucell | 0.0% | 0.0% | 0.0% | 0.0% | 5.0% | 39.0% | 0.0% | 48.0% | 98.0% |
| gbm | ucell_set | 0.0% | 0.0% | 0.0% | 0.0% | 4.0% | 36.0% | 0.0% | 44.0% | 95.0% |
| pancreas | aucell | 0.0% | 6.0% | 41.0% | 34.0% | 63.0% | 80.0% | 69.0% | 99.0% | 100.0% |
| pancreas | aucell_set | 0.0% | 2.0% | 6.0% | 28.0% | 54.0% | 75.0% | 56.0% | 96.0% | 100.0% |
| pancreas | fry_mixed | 2.0% | 73.0% | 100.0% | 0.0% | 2.0% | 11.0% | 0.0% | 65.0% | 98.0% |
| pancreas | scgseca | 0.0% | 0.0% | 4.0% | 0.0% | 0.0% | 74.0% | 1.0% | 74.0% | 100.0% |
| pancreas | scgseca_quantile | 0.0% | 1.0% | 16.0% | 5.0% | 54.0% | 93.0% | 35.0% | 86.0% | 100.0% |
| pancreas | ucell | 0.0% | 0.0% | 11.0% | 19.0% | 68.0% | 91.0% | 58.0% | 97.0% | 100.0% |
| pancreas | ucell_set | 0.0% | 0.0% | 0.0% | 19.0% | 61.0% | 91.0% | 52.0% | 96.0% | 100.0% |

## Mixture classes vs quantile classes

Mean power over every altered scenario, lfc and set size:

- gbm, scgseca: 17.4%
- pancreas, scgseca: 28.1%
- gbm, scgseca_quantile: 20.7%
- pancreas, scgseca_quantile: 43.3%

## Cells left out (mixture not fitted)

- gbm: mean 0.7%, max 1.9% of cells per case
- pancreas: mean 5.9%, max 8.8% of cells per case

UCell and AUCell here are reimplementations of the published scores (Bioconductor was not reachable when this ran); rerun with the real packages before publication.

## Note on the direction rule

A diagnostic rerun of one case (pancreas, uniform, lfc 1, 100 genes, seed 1; all 10 altered sets found) shows that HE4 falls in every found set (delta_HE4 −0.08 to −0.12) and ME/HE1 rise, but delta_LE is near zero and negative in 2 of 10 sets. Lowered genes that were already in LE drop to "not expressed", which is not counted, so the LE share barely moves. The rule fails on its LE half; no set was called in the wrong direction at the top of the distribution. The rule was fixed before the run and is reported as written.

## Deviations from the plan (to approve)

- 5 seeds per dataset, not the plan's 50 (runtime). Pancreas power gap per seed: 0.25, 0.21, 0.11, 0.11, 0.29 — all past the 0.10 margin; FPR peaks at 4.4% against 7.5%.
- In this run the competitors had 1000 permutations and scGSECA 2000, a lower FDR floor that favoured scGSECA. The code now gives every method the same count; the numbers above were not rerun.
- GBM uses immune cells (the most frequent annotated type), not tumour cells.
- The plan's power rule compares with the set-aware UCell/AUCell; under the spec's literal "better of UCell and AUCell", GBM would also fail power (gap 0.137 against plain AUCell).
- With quantile classes instead of the mixture, scGSECA passes the power rule on both datasets (43.3% vs 46.6% pancreas, 20.7% vs 25.9% GBM).

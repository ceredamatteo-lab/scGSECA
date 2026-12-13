# scGSECA go/no-go benchmark

Results from `Results/confirm/results.csv`: 10 seeds per dataset; datasets pancreas, gbm, lawlor.

## Decision

- Calibrated (FPR ≤ 7.5% in null and depth, every dataset): **yes**
- Power (≥ best of ucell_set / aucell_set − 0.10, every dataset): **no**
- Direction (pooled over found uniform sets, ≥ 0.9 have shift < 0): **yes**
- Complete (every dataset, seed and case present): **yes**
- **GO: no**

| dataset | fpr_null | fpr_depth | power_scgseca | power_best_same_null | power_ucell | power_aucell | direction | complete | calibrated | power_ok | direction_ok |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gbm | 4.4% | 4.0% | 22.1% | 28.6% | 24.1% | 31.6% | 96.6% | TRUE | TRUE | TRUE | TRUE |
| lawlor | 4.5% | 4.2% | 27.2% | 37.5% | 41.7% | 40.3% | 100.0% | TRUE | TRUE | FALSE | TRUE |
| pancreas | 4.0% | 4.2% | 44.5% | 49.4% | 51.8% | 56.7% | 99.8% | TRUE | TRUE | TRUE | TRUE |

## False positive rate (unaltered sets with p ≤ 0.05)

| dataset | method | both | cells | depth | null | uniform |
|---|---|---|---|---|---|---|
| gbm | aucell | 4.8% | 7.3% | 4.8% | 4.8% | 12.4% |
| gbm | aucell_set | 3.4% | 5.6% | 3.9% | 4.0% | 8.6% |
| gbm | fry_mixed | 9.4% | 9.5% | 9.7% | 9.0% | 9.6% |
| gbm | scgseca | 3.5% | 4.6% | 4.0% | 4.4% | 5.8% |
| gbm | ucell | 4.9% | 6.5% | 5.3% | 4.9% | 8.4% |
| gbm | ucell_set | 4.0% | 5.3% | 4.2% | 4.0% | 7.0% |
| lawlor | aucell | 4.4% | 5.0% | 4.5% | 4.5% | 7.9% |
| lawlor | aucell_set | 2.3% | 3.2% | 3.1% | 3.2% | 3.9% |
| lawlor | fry_mixed | 6.7% | 6.9% | 6.3% | 6.6% | 7.0% |
| lawlor | scgseca | 4.0% | 4.4% | 4.2% | 4.5% | 4.9% |
| lawlor | ucell | 3.7% | 5.1% | 3.8% | 3.8% | 7.9% |
| lawlor | ucell_set | 2.3% | 3.7% | 3.1% | 2.9% | 5.0% |
| pancreas | aucell | 5.7% | 9.5% | 5.5% | 5.4% | 20.7% |
| pancreas | aucell_set | 2.5% | 6.6% | 4.3% | 4.3% | 10.7% |
| pancreas | fry_mixed | 2.4% | 2.5% | 2.5% | 2.2% | 2.7% |
| pancreas | scgseca | 3.5% | 5.3% | 4.2% | 4.0% | 6.4% |
| pancreas | ucell | 5.6% | 11.2% | 5.4% | 5.3% | 20.1% |
| pancreas | ucell_set | 3.6% | 9.3% | 4.7% | 4.6% | 14.5% |

## Power (share of altered sets found at FDR ≤ 0.05)

| dataset | method | both lfc 0.25 | both lfc 0.5 | both lfc 1 | cells lfc 0.25 | cells lfc 0.5 | cells lfc 1 | uniform lfc 0.25 | uniform lfc 0.5 | uniform lfc 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| gbm | aucell | 0.0% | 1.5% | 5.0% | 5.0% | 23.0% | 52.0% | 20.5% | 77.5% | 100.0% |
| gbm | aucell_set | 0.0% | 0.5% | 1.5% | 2.5% | 22.0% | 51.0% | 13.0% | 69.0% | 97.5% |
| gbm | fry_mixed | 2.5% | 8.0% | 74.5% | 1.5% | 2.0% | 3.5% | 1.5% | 6.5% | 65.5% |
| gbm | scgseca | 1.0% | 0.0% | 0.5% | 0.5% | 8.5% | 43.0% | 1.0% | 46.5% | 98.0% |
| gbm | ucell | 0.0% | 0.0% | 0.5% | 1.0% | 13.0% | 48.0% | 4.0% | 53.5% | 97.0% |
| gbm | ucell_set | 0.0% | 0.0% | 0.0% | 1.0% | 11.5% | 44.5% | 2.0% | 47.5% | 94.0% |
| lawlor | aucell | 1.5% | 11.0% | 41.0% | 6.5% | 28.0% | 45.0% | 41.5% | 88.5% | 100.0% |
| lawlor | aucell_set | 0.0% | 3.5% | 9.0% | 5.5% | 25.5% | 41.0% | 32.0% | 76.0% | 87.5% |
| lawlor | fry_mixed | 3.0% | 72.0% | 99.0% | 1.5% | 4.0% | 22.0% | 2.5% | 66.0% | 100.0% |
| lawlor | scgseca | 0.0% | 0.0% | 18.5% | 0.0% | 8.5% | 55.5% | 1.5% | 61.0% | 99.5% |
| lawlor | ucell | 0.5% | 2.0% | 28.0% | 7.5% | 39.5% | 60.0% | 44.0% | 94.0% | 100.0% |
| lawlor | ucell_set | 0.0% | 0.5% | 11.5% | 4.5% | 38.0% | 58.5% | 39.5% | 85.5% | 99.5% |
| pancreas | aucell | 0.5% | 9.5% | 37.0% | 32.5% | 72.0% | 84.5% | 75.0% | 99.5% | 100.0% |
| pancreas | aucell_set | 0.0% | 2.0% | 11.0% | 31.0% | 68.5% | 78.0% | 61.5% | 93.5% | 99.5% |
| pancreas | fry_mixed | 0.5% | 74.0% | 99.0% | 0.5% | 1.0% | 14.0% | 1.5% | 63.0% | 99.5% |
| pancreas | scgseca | 0.0% | 0.0% | 12.5% | 5.0% | 54.5% | 91.0% | 42.0% | 95.5% | 100.0% |
| pancreas | ucell | 0.0% | 0.0% | 16.0% | 23.5% | 71.0% | 93.5% | 63.0% | 99.0% | 100.0% |
| pancreas | ucell_set | 0.0% | 0.0% | 4.0% | 22.0% | 67.5% | 91.0% | 54.5% | 99.0% | 100.0% |


UCell and AUCell here are reimplementations of the published scores (Bioconductor was not reachable when this ran); rerun with the real packages before publication.

## Reading the result (descriptive, does not change the verdict)

- The rule was committed (8c9c2fb, 15:11) before the run started (~15:22, from 000bc00); seeds 6-15 and GSE86469 were never used before. The verdict above is the pre-stated one.
- The NO-GO comes from one rule on one dataset: Lawlor power gap 0.104 against a 0.10 margin. Gap per seed (best set-aware competitor minus scGSECA): lawlor 0.128 0.067 0.061 0.072 0.111 0.133 0.106 0.178 0.083 0.100 (bootstrap 95% over seeds 0.084-0.126); gbm mean 0.064 (0.035-0.098); pancreas mean 0.061 (0.037-0.083).
- Where scGSECA loses power on Lawlor: small uniform changes (lfc 0.25: 0.02 vs 0.32-0.40) and changes in 25% of cells at lfc 0.25-0.5 (0.00/0.08 vs 0.04-0.06/0.26-0.38). At lfc 1 it matches or beats them (uniform 1.00; cells 0.56 vs 0.41-0.58; both 0.18 vs 0.09-0.12).
- Calibration and direction pass everywhere: FPR 4.0-4.6% (null and depth); shift < 0 in 96.6-100% of found uniform sets.
- The final line of the run log is a parse error from an edit to run_benchmark.R made while it ran (R reads a script lazily); it came after the last case was written, and all 660 cases are present.

## Validation against the Bioconductor AUCell package (1.24.0)

All 660 confirmatory cases were re-scored with `AUCell::AUCell_calcAUC` (aucMaxRank 5% of genes) and tested with the same within-donor label permutation (`Scripts/benchmark/validate_aucell.R`, `Results/confirm/aucell_validation.csv`). Per-set score correlation with the reimplementation: median 0.99995 (lowest 0.9976; the difference is random tie-breaking). Mean power per dataset is identical to four decimals (pancreas 0.5672, GBM 0.3161, islet 0.4033); the null false-positive rate differs by at most 0.25 percentage points. The UCell package could not be installed here (a CRAN dependency is blocked), so UCell remains a reimplementation.

## Validation against the Bioconductor UCell package (2.14.0)

All 660 confirmatory cases were re-scored with `UCell::ScoreSignatures_UCell` (maxRank 1500) and tested with the same within-donor label permutation (`Scripts/benchmark/validate_ucell.R`, run on cgb-tower). Per-set score correlation with the reimplementation: 0.9999997 in every case. Power is identical in all 540 altered cases (pancreas 0.5178, GBM 0.2411, islet 0.4039); the null false-positive rate is identical in 653 of 660 cases and differs by at most 1.1 percentage points (one set) in the rest. Both competitors of the benchmark are therefore equivalent to their published packages, and the confirmatory verdict stands as reported.

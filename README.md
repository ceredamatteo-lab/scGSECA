# scGSECA — gene set enrichment class analysis for single cells

scGSECA discretizes each cell's expression profile into six fixed quantile classes and tests whether a gene set's class composition differs between two cohorts of cells from the same donors. It reports which part of the expression distribution moves and in which direction.

## How it works

1. **Classes.** In every cell, expressed genes (TPM > 0) are ranked and cut into fixed bands: LE [0, 16%), ME [16, 32%), HE1 [32, 48%), HE2 [48, 64%), HE3 [64, 80%), HE4 [80, 100%]. Genes that are not expressed are class 0 and are never tested.
2. **Score.** For each gene set, each class gets a 2×2 likelihood-ratio test (in the class vs the other five, cohort X vs Y). The six results are combined by Fisher's method into log AS, a ranking score.
3. **Significance.** A set is called only if it beats both tests below (p = the larger of the two), followed by Benjamini–Hochberg FDR:
   - cohort labels shuffled within donor;
   - random gene sets matched for size and detection.
4. **Direction.** `delta_<class>` is the change in each class share (X minus Y). `shift` is the change in mean class with class 0 counted; negative means the set is lower in X. `agree_<class>` counts the donors that agree with the overall change.

## Input

- Length-normalised values (TPM) from a full-length protocol (Smart-seq2, SMARTer, C1). Raw or UMI counts are refused.
- A metadata table (.csv or .tsv) with one row per cell. Cell names go in a column called `cell`, in the row names (as R's `write.csv` / `write.table` write them), or in the first column. It needs a group column and, ideally, a donor column. Only donors with cells in both groups are compared; cells with an empty label or donor are left out, with a message.
- Gene sets as a `.gmt` file or an `.rds` named list. Gene names must match the matrix row names.

## Command line

```
Rscript Scripts/R/run_scgseca.R --tpm TPM.rds --metadata meta.csv --feature cell_type \
  --donor donor --sets hallmark.gmt --mode 1vsrest --out results/
```

The output directory gets one `<contrast>.csv` and one `<contrast>_ecmap.pdf` per contrast. A contrast that cannot be run (for example, no donor has cells in both groups) gets `<contrast>.error.txt`; the others still run, and the command exits with status 1. Unknown options are refused. Contrasts are named `A_vs_rest` (mode `1vsrest`) or `A_vs_B` (mode `1vs1`, A before B in sorted order); in `A_vs_B`, A is X. Labels are matched exactly.

From R:

```r
source("Scripts/R/sc_classes.R"); source("Scripts/R/sc_score.R")
source("Scripts/R/sc_gseca.R");   source("Scripts/R/sc_ecmap.R")
k   <- assign_classes(tpm)
res <- scgseca(k, cohort, sets, donor)   # cohort: factor named by cell, level 2 = X
sc_ecmap(res, file = "ecmap.pdf")
```

## Limits

- The pre-stated benchmark rule (`docs/superpowers/specs/2026-12-11-scgseca-quantile-design.md`) was met for calibration (false positives 4.0–4.6%, also with unequal depth) and direction (96.6–100%), but **not for power**: on the islet data scGSECA was 0.104 below the best set-aware rank score, against a 0.10 margin (`Results/confirm/summary.md`).
- Less sensitive than rank scores (UCell, AUCell) to changes up to about 1.4-fold and to changes in a minority of cells; comparable at two-fold changes.
- The UCell and AUCell results in the benchmark come from reimplementations of their published scores, not the Bioconductor packages; rerun with the packages before citing the comparison.
- Sets whose genes move in both directions are rarely detected.
- The default permutation count is max(1000, 20 × number of sets that overlap the matrix), and run time grows roughly with the square of the number of sets: collections such as MSigDB C2 or GO BP (thousands of sets) are impractical. Use a focused collection (for example Hallmark).
- Droplet / UMI data are not supported yet.

## Tests and benchmark

- Tests: `Rscript -e 'testthat::test_dir("tests/testthat")'`
- Benchmark: `Scripts/benchmark/` (see `run_benchmark.R`). Results and the pre-stated rule are in `Results/confirm/` and `docs/superpowers/specs/`.

The first implementation is in `Scripts/legacy/` and must not be used for new results (see its README).

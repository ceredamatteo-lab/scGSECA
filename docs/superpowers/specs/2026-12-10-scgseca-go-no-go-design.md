# scGSECA: GSECA for single cells - design

**Status:** for approval. Decided by Matteo (10 Dec 2026): peer-reviewed method paper; move GSECA from bulk to single cells by discretizing each cell's expression profile; compare two cohorts of cells; keep AS and take significance from permutation (approach A). Items marked *(proposal)* are calls made here.

## Intent

Each cell takes the place of a bulk sample. Fit its low/high mixture, assign expression classes, compare two cohorts of cells, show an EC map. Test the method on real cells before rebuilding any figure.

## Method

1. **Discretize.** Two-component mixture for every cell; classes `LE, ME, HE1-HE4` among expressed genes. No unimodal branch, as in bulk GSECA. Cells that cannot be fitted are left out and reported.
2. **Score.** For each gene set, test each class between cohorts and combine the six log p-values into AS. AS is a score for ranking, not a p-value.
3. **Significance.** Two permutation p-values, and the larger one is reported:
   - `p_label`: cohort labels shuffled among cells of the same donor.
   - `p_set`: random gene sets of the same size and detection rate. This stops a general difference between cohorts from marking every set as altered.
   BH across gene sets.
4. **Show.** EC map, plus the number of donors that change in the same direction.

The per-class test is the likelihood-ratio form of the 2x2 test, not Fisher's exact test *(proposal)*. With these counts the two nearly agree (log AS -9.53 vs -9.33 in a check), it does not underflow, and it makes thousands of permutations possible.

## Limits to state in the paper

- Both cohorts must contain cells from the same donors. Healthy vs diabetic is not testable this way.
- The result describes the donors studied; donor agreement is reported, not tested.
- Full-length protocols with length-normalised values (TPM) only *(proposal)*. In the check below the mixture fit failed on 65-100% of cells when given raw counts, because many genes share the same low value.

## Early evidence

Synthetic check, 4 donors, 40 + 40 cells each, 3,000 genes, 60 sets, 4 runs per setting, 10 Dec 2026. First three rows: share of null sets with p <= 0.05. Last three: share of altered sets found at BH 0.05.

| Setting (low depth, about 10,000 reads) | Old AS read as a p-value | New method | UCell-like rank score |
|---|---|---|---|
| No effect | 6% | 1% | 5% |
| Small donor-specific differences | 12% | 1% | 10% |
| Cohort X at half the depth | 100% | 3% | 97% |
| Altered in all cells | 97% | 94% | 100% |
| Altered in 25% of cells | 72% | 9% | 100% |
| Half of genes up, half down | 56% | 0% | 28% |

At about 100,000 reads the "25% of cells" case rose to 41%, against 100% for the rank score. False positives stay controlled and uniform changes are found, but sensitivity to partial changes is low. Real data will decide; the numbers above are invented-data estimates from few runs.

## Approaches considered

| Approach | Trade-off |
|---|---|
| **A. Keep AS, significance by permutation (chosen)** | Closest to GSECA; fits cohorts of cells from the same donors; cannot test healthy vs diabetic |
| B. Test between donors | Handles healthy vs diabetic; no longer GSECA |
| Repair the old scripts in place | Keeps faults that disappear once the unimodal branch and the old bootstrap are retired |

## Go rule *(proposal, fixed before the confirmation runs)*

On both datasets:

1. At most 7.5% of null sets with p <= 0.05, with no effect and with unequal depth.
2. Mean power over the three alteration types no more than 0.10 below the better of UCell and AUCell.
3. Among altered sets found in the uniform setting, LE and HE4 change in the implanted direction in at least 90%.

If 1 and 3 hold but 2 fails, the choice is Matteo's: a paper about interpretable classes with a stated loss of sensitivity, or a better score.

## Non-goals

The bimodality analysis, the manuscript, Figures 1-6, package conversion, and correcting bulk GSECA. Each needs its own plan.

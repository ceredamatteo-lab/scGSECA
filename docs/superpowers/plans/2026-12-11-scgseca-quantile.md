# scGSECA quantile classes Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans. Steps use checkbox (`- [ ]`) syntax.

**Goal:** Make per-cell quantile classes the scGSECA method and run the pre-stated confirmatory benchmark.

**Architecture:** Replace the mixture in `Scripts/R/sc_classes.R`; add `shift` to `scgseca()`; adapt the benchmark (methods, runner, go rule, a third loader); run seeds 6-15.

**Tech Stack:** R, testthat, edgeR (fry).

**Spec:** docs/superpowers/specs/2026-12-11-scgseca-quantile-design.md

## Global Constraints

- Bands exactly 0, .16, .32, .48, .64, .80, 1; ties average; position (rank - 0.5)/n.
- Seeds 6:15; thresholds 0.075 / 0.10 / 0.9; direction pooled over found sets.
- No suppressWarnings around statistics; no installs at load; match by name; no push.

## Review Focus

1. A cell with a single expressed gene, or with all expressed values tied: classes still defined, no error. Task 1.
2. A set with no expressed gene-cell pair in X or Y: shift is finite (0), not NaN. Task 2.
3. The class cache in tests and in the runner must not serve mixture classes after the switch. Tasks 1, 3.
4. Lawlor gene IDs are Ensembl: mapped by gene_id_ensg, duplicates summed. Task 3.
5. Direction with zero found sets in every case: NA, and direction_ok FALSE (never silently TRUE). Task 3.

---

### Task 1: quantile classes as the method

**Files:** Modify `Scripts/R/sc_classes.R`, `tests/testthat/test-classes.R`, `tests/testthat/helper-source.R`.

**Interfaces:** Produces `classes_for_cell(x) -> integer` (never NULL), `assign_classes(tpm, cores = 1) -> integer matrix`, `CLASS_BREAKS`.

- [ ] Step 1: tests — band shares on 1000 distinct values are .16/.16/.16/.16/.16/.20 (±.001); zeros stay 0; a cell with one expressed gene and a cell with all-tied values get classes without error; tied counts still refused; every cell kept (ncol out = ncol in).
- [ ] Step 2: run, watch fail.
- [ ] Step 3: implement; remove fit_cell / mixtools; helper cache keyed also by a version tag "quantile-v1".
- [ ] Step 4: full suite passes. Commit "feat: quantile classes replace the mixture".

### Task 2: shift column

**Files:** Modify `Scripts/R/sc_gseca.R`, `tests/testthat/test-gseca.R`.

**Interfaces:** Produces column `shift` in the scgseca() result.

- [ ] Step 1: tests — raised set s1 has shift > 0; a set lowered in X has shift < 0; finite for every set.
- [ ] Step 2: fail. Step 3: implement (mean class including 0 over gene-cell pairs, X minus Y). Step 4: suite passes; commit.

### Task 3: benchmark adapted

**Files:** Modify `Scripts/benchmark/methods.R`, `run_benchmark.R`, `decide.R`, `datasets.R`, `summarize.R`, tests.

**Interfaces:** Consumes `shift`, `assign_classes`. Produces CSV columns `direction`, `n_found`; `decide()` with pooled shift rule; `load_dataset("lawlor")`.

- [ ] Step 1: tests — decide: direction pooled (0.95 over 20 found from cases 1.0/10 and 0.9/10 → ok; 0.8 → not ok; no found → not ok); METHODS has scgseca, ucell, aucell, ucell_set, aucell_set, fry_mixed only; parse_lawlor on a 3-gene fixture maps Ensembl IDs and keeps beta cells with donor ids.
- [ ] Step 2: fail. Step 3: implement; runner uses assign_classes (no mixture cache), records direction = share of found uniform sets with shift < 0 and n_found. Step 4: suite; commit.

### Task 4: confirmatory run

- [ ] Step 1: commit spec and plan (done before this task starts).
- [ ] Step 2: `Rscript Scripts/benchmark/run_benchmark.R --seeds 6:15 --datasets pancreas,gbm,lawlor --out Results/confirm/results.csv`, then `--decide`.
- [ ] Step 3: `Results/confirm/summary.md` (rule, table, FPR/power per method and scenario, exploratory notes). Commit.
- [ ] Step 4: STOP for Matteo.

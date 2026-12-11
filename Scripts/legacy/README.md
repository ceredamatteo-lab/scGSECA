# Legacy scGSECA code — do not use for new results

These scripts are the first implementation of scGSECA (mixture-based discretization,
unimodal/bimodal branches, Jenks breaks, the original association score and p-values).
The code review of December 2026 found known errors in them, including:

- cohort labels and empirical p-values computed incorrectly;
- an association score that is not comparable across gene sets;
- unimodal/bimodal class assignments that reverse the biology reported in the old drafts.

They are kept only so that old results can be traced. New analyses use
`Scripts/R/run_scgseca.R` (quantile classes, `sc_gseca.R`, `sc_ecmap.R`).
`Scripts/R/run_normalization.R` still loads normalization helpers from
`scGSECA_general_config.R`; nothing else in it is used.

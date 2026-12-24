# Verification record

The analyses use all 13 quarterly deletion lists. The [archive guide](../README.md) provides commands to check and reproduce the calculations.

`raw_input_hashes.csv` records the names, encodings, sizes and SHA-256 digests of the 52 study tables and 13 deletion files. The root `SHA256SUMS.csv` covers archive contents except the manifest. `raw_preparation.json` records source counts and deletion matches: 5,298,285 DEMO rows, 4,576,342 distinct cases after version selection, 23,589 matched deletions and 4,552,753 retained cases. `supplementary_selection_counts.json` records indication and date selection counts.

`aggregate_checks.json` records arithmetic and list checks. Run `code/verify_published_results.py` and `revision/verify_aggregates.py` to check distributed aggregate data. `exact/intervals.R` checks Wald estimates and conditional exact decisions. `exact/paired_draws.R` checks all Wald draws against supplied summaries and applies exact screening to the same samples. The corresponding count data are supplied. `context/report_context.py` checks report characteristics when run on the source files.

These checks address data processing, arithmetic and reproducibility. They cannot establish reporting completeness, validate diagnoses or remove confounding.

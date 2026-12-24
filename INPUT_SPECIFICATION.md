# Input specification

## Quarterly source files

Use the 13 consecutive ASCII releases from 2023Q2 through 2026Q2 inclusive from the FDA [quarterly data extract archive](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html). Extract one copy of each of the following five files per quarter under `RAW`. The filenames below illustrate the first quarter.

| Filename | Fields used |
|---|---|
| `DEMO23Q2.txt` | PRIMARYID, CASEID, CASEVERSION, FDA_DT, INIT_FDA_DT, SEX |
| `DRUG23Q2.txt` | PRIMARYID, ROLE_COD, DRUGNAME, PROD_AI |
| `REAC23Q2.txt` | PRIMARYID, PT |
| `INDI23Q2.txt` | PRIMARYID, INDI_PT |
| `DELETE23Q2.txt` | One CASEID per nonblank line, without a header |

The analysis reads 65 files, comprising 52 data tables and 13 quarterly deletion lists.

`code/prepare.py` searches subdirectories and matches filenames without regard to case. Missing or duplicate required filenames stop the run. It verifies the SHA-256 digest of each file it reads against `verification/raw_input_hashes.csv`. Preserve the original bytes, including line endings. If a digest differs, check the release and any local reformatting. The four data tables use a header row, UTF-8 encoding, a dollar-sign delimiter and no CSV quoting.

The [paired subsampling script](exact/paired_draws.md) uses all 65 files for the all-quarter deletion procedure. The [report characteristics script](context/README.md) reads only DEMO, DELETE, DRUG and INDI for all 13 quarters. For Table S10 it also reads AGE, AGE_COD, OCCP_COD and REPORTER_COUNTRY directly from DEMO. The six-field DEMO extract used for screening is unchanged.

## Report versions and deletions

1. For 2023Q2 through 2026Q1, select one DEMO row per CASEID. Rank by highest numeric CASEVERSION, latest FDA_DT and highest numeric PRIMARYID, in that order. If all three keys tie across quarters, retain the earliest source quarter at this stage.
2. Combine the retained rows with the 2026Q2 DEMO rows and rank again using the same keys. At this update stage, an exact tie favors the later source quarter.
3. Apply deletions to the selected CASEIDs before restricting by date, sex, drug role or indication. The primary procedure uses the union of all 13 deletion lists. A match to any list excludes the case once. No earlier case version is substituted following deletion.
4. Link DRUG, REAC and INDI to the retained PRIMARYID in the retained source quarter. The output contains `preparation.json` and Parquet partitions such as `table=DEMO/year=2023/quarter=Q2/`. Each retained dataset has unique CASEIDs and PRIMARYIDs.

## Study selection

The study window runs from 12 May 2023 through 30 June 2026 inclusive. S0–S4 use the initial FDA receipt date (INIT_FDA_DT). S5 uses FDA_DT on the retained version, which can reflect the manufacturer's latest receipt date for follow-up reports. The earlier-window check restricts S0 to initial receipt through 11 September 2024 and keeps the versions selected from the complete extract.

The analysis trims drug and indication strings, collapses internal whitespace and converts them to uppercase. The full normalized DRUGNAME or PROD_AI must match an included term in `dictionaries/drug_dictionary.csv`. S4 requires at least one matching INDI_PT anywhere on the report in each group. The indication may be linked to a different drug.

PT strings retain their original case after trimming and collapsing whitespace. Each report contributes once per distinct PT and once per group containing any of its PTs. All eligible reports enter the denominators, including reports with no recorded PT.

## Outputs and Wald screening

Each analysis directory contains `analysis.sqlite` with selection flags and distinct report–PT pairs, `retained_demographics.parquet` with the six DEMO fields and a `results/` directory of aggregate outputs. The report-level files remain local.

For each rule and PT, a and b count exposed reports with and without the PT. The corresponding comparator counts are c and d. No ROR or interval is estimated if a and c are both zero. Otherwise, any zero cell triggers addition of 0.5 to all four cells for the estimate and its log-scale 95% confidence interval. Screening requires at least three exposed reports with the PT (original count a ≥ 3) and an unrounded lower 95% confidence limit above 1 for the ROR. No multiplicity adjustment is applied.

Prespecified PT name-matching rules in `dictionaries/full_spectrum_pt_classification_rules.csv` assign each PT to a category. Among PTs meeting both thresholds, the primary comparison lists exclude label-defined hepatic PTs and specified terms related to drug use, reporting circumstances or product problems. The remaining PTs have `analysis_stratum=clinical_ae`.

For a PT on the S0 list but absent from an alternative list (S1–S5), identify the first applicable category under the alternative rules. The order is absence from both report groups, fewer than three exposed reports, ROR at or below 1, then ROR above 1 with a lower confidence limit at or below 1. The second category combines zero exposed reports when the comparator count is positive with one or two exposed reports. The matrix preserves these states separately. During revision, we extended this procedure to PTs on an alternative list but absent from S0, using the counts, RORs and confidence intervals in S0.

## Post hoc conditional exact screening

For Table S9, `exact/intervals.R` reads the aggregate PT and group counts and earlier-window PT counts for the all-quarter deletion procedure. It applies two-sided equal-tailed 95% conditional exact limits to the original four cells without adding 0.5. The exposed count threshold, primary PT scope, report definitions and groups stay fixed. A table with no events in either arm has no estimable interval. No multiplicity adjustment is applied.

For each paired draw, `exact/draw_cells.csv.gz` contains the policy, draw number, PT and counts a and c for primary-scope terms with a ≥ 3. The other two cells follow from the corresponding S4 totals in `observed_sets.csv`. The [interval guide](exact/intervals.md) and [paired sampling guide](exact/paired_draws.md) describe the aggregate inputs and outputs.

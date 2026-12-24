# Fezolinetant in FAERS: sensitivity of preferred term lists to report selection

This repository contains the Python and R code, analysis specifications and aggregate results for the study *Sensitivity of fezolinetant preferred term lists to report-selection rules in a disproportionality analysis of the FDA Adverse Event Reporting System*.

**Citation.** Yinping Liu, Lingfang Dong, Yan Wang and Shujuan Zhao. *Fezolinetant in FAERS: Analysis code for the sensitivity of preferred term lists to report-selection rules*. Version 1.0.0 [software]. See [CITATION.cff](CITATION.cff).

**Reuse.** The code is available under the [MIT License](LICENSE-MIT). The authors’ documentation and original aggregate materials are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [Terms of reuse](LICENSE.md) for the scope of each license.

To check the supplied counts and calculations without downloading FAERS, start with [Check the supplied aggregate data](#check-the-supplied-aggregate-data). To reconstruct report selection from the FDA quarterly files, see [Rebuild the analyses](#rebuild-the-analyses).

The code archive and the manuscript’s Supplementary File S1 are separate resources. The scripts are distributed here. In the original scripts, references to the File S1 root mean the directory containing this README.

The analyses used quarterly FAERS ASCII files from 2023Q2 through 2026Q2 and excluded cases listed in any of the 13 quarterly deletion files. The analyses used the same case-version criteria, six report-selection rules (S0–S5), preferred term (PT) definitions, screening thresholds and 15 predefined PT groups.

The primary screen uses two-sided 95% log-Wald confidence intervals. The directories below contain the Wald results. Supplementary Table S9 compares these with a post hoc conditional exact screen using the same report selection. Supplementary Table S10 describes report characteristics using all 13 deletion files.

| Analysis | Retained reports before study restrictions | S0 exposed / comparator | S0–S5 results | Additional analyses |
|---|---:|---:|---|---|
| Primary, all 13 lists | 4,552,753 | 1,814 / 2,012,841 | `published_results/` | `revision/results/` |

The [verification record](verification/README.md) documents checks of the corrected dataset and the supplementary analyses.

## Study records and analysis identifiers

The [study timeline](provenance/study_timeline.md) describes how we used a preliminary FAERS screen to select the 15 PT groups for the secondary analysis in this study. We did not submit or publish the screening results separately. The timeline also documents when we specified the six rule sets and added the 2026Q2 data. The [preliminary screening table](provenance/early_screen.csv) records the 23 terms considered for grouping on 27 August 2026. Its counts reflect different report-selection and comparator criteria from S0. The six-rule analyses use the [fixed group definitions](config/frozen_candidate_definitions.csv).

The plan identifier `REV02_ALL13` in the configuration and PT matrix denotes the primary Wald analysis using all 13 deletion lists. The `exact/` directory contains the post hoc comparison of Wald and conditional exact intervals using the corrected report selection.

## Check the supplied aggregate data

Run all commands in this guide from the root of the extracted archive. These two checks require only the Python standard library.

```sh
python code/verify_published_results.py
python revision/verify_aggregates.py --results revision/results
```

The first command checks the archive manifest, recalculates reporting odds ratios (RORs), confidence intervals and screening decisions, and verifies PT lists and pairwise overlaps. It also summarizes list changes in both directions and comparisons with S0 under three PT scopes. The second command checks date totals, early-window results and the arithmetic of all 1,000 draws for the analysis. Reconstructing report membership and regenerating the draws require the quarterly files.

### Supplementary Table S9 from supplied counts

Use base R (tested with 4.5.3). Replace `CHECK` with an existing writable directory outside the archive. Both output subdirectories must be new.

```sh
Rscript --vanilla exact/intervals.R --out CHECK/intervals
Rscript --vanilla exact/paired_draws.R --intervals CHECK/intervals --out CHECK/paired
```

Compare the two directories with `exact/interval_results/` and `exact/draw_results/`, respectively. The [interval guide](exact/intervals.md) describes the four-cell estimates and eligibility rules. The [paired sampling guide](exact/paired_draws.md) describes the draw-level counts, reference lists and checks. Both steps use distributed aggregate data.

For Table S9D, use the existing rows for policy all13 and selections S0 and S4 in [pt_intervals.csv](exact/interval_results/pt_intervals.csv). Identify PTs with wald_in_list equal to 1 in both lists and exact_in_list equal to 0 in either or both. The table reports wald_lower95 and exact_lower95. Use the unrounded values for screening. For the abdominal pain example, [group_intervals.csv](exact/interval_results/group_intervals.csv) distinguishes each component PT from the group under candidate ID D03. The group counts each report once even if it contains both PTs.

## Rebuild the analyses

The tested environment used Python 3.9.6, SQLite 3.51.0 through Python's `sqlite3` module, pandas 2.3.3, PyArrow 21.0.0 and NumPy 2.0.2. Matplotlib 3.9.4 is used only for plotting. Install the pinned packages in a separate Python environment.

```sh
python -m pip install -r requirements.txt
```

Follow the [input specification](INPUT_SPECIFICATION.md) to assemble the 65 source files. Replace `RAW` with their root directory. Replace `RETAINED` and `WORK` with two distinct paths for new directories outside the archive and source data. The scripts create these directories. Keep report-level data in a private workspace.

### Primary analysis

```sh
python code/prepare.py --raw RAW --out RETAINED
python code/reproduce.py --retained RETAINED --work WORK
python code/compare_results.py --results WORK/results
python code/check_selection.py --retained RETAINED --work WORK
```

The [guide to subsampling and receipt dates](revision/README.md) describes the random draws, date comparisons, earlier-window analysis and Supplementary Figure S2.

### Rebuild the inputs for Tables S9 and S10

These Python commands read the original quarterly files directly. They can run independently of the SQLite reconstruction. Use an existing `CHECK` directory as above and new output names.

```sh
python exact/draw_cells.py --raw RAW --out CHECK/draw_cells.csv.gz
Rscript --vanilla exact/paired_draws.R --cells CHECK/draw_cells.csv.gz --out CHECK/paired_from_raw
python context/report_context.py --raw RAW --out CHECK/report_context.csv
```

The R command uses the supplied observed intervals by default. Compare its results with `exact/draw_results/`. The [report characteristics guide](context/README.md) explains the additional DEMO fields and the comparison with `context/report_context.csv`.

## Data and code

- `code/engine.py` implements the selection and statistical rules. `config/` and `dictionaries/` document the six specifications, exposure and indication terms, PT name-matching rules and fixed PT groups. Historical group labels record how we prioritized the groups before comparing S0–S5. Insomnia is a descriptive reference.
- The primary `pt_specification_results.csv.gz` corresponds to Supplementary Data S1. The flag `signal=1` indicates that a PT met both statistical screening thresholds. Prespecified PT name-matching rules assign each PT to a category (`analysis_stratum`). The primary Wald lists retain only PTs with `signal=1` and `analysis_stratum=clinical_ae`. The field `novel_candidate_eligible` is a historical designation and plays no role in list selection or assessment of novelty in this study. Supplementary Data S2 covers `label_control_liver` and strata beginning with `special_`. For PTs entering or leaving a list relative to S0, the first applicable category is assessed separately under the rule set whose list lacks the PT.
- The estimates describe reporting disproportionality. They cannot establish incidence, causation or comparative safety.

The archive contains aggregate results and code. It omits individual reports and licensed terminology files. The English MedDRA lookup, prioritization of PT groups before the S0–S5 comparisons and literature review are separate from the report-level calculations.

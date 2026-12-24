# Supplementary Table S10

This post hoc description uses only the primary analysis with the union of all 13 deletion lists. It does not change the screening criteria, report selections or PT definitions. The table compares report composition. There was no independent-sample test, matching or statistical adjustment. S4 is nested within the corresponding S0 group.

## Reproduce

From the extracted code archive root, use Python and NumPy as specified in the main guide. Replace RAW with the root of the extracted ASCII files and WORK with an existing writable directory outside RAW. Choose a new output filename.

```sh
python context/report_context.py --raw RAW --out WORK/report_context.csv
```

The script checks the source file digests, counts in the selection flow and indication counts in Table S2, and compares the complete summary with `context/report_context.csv`. It refuses to overwrite an existing file. All report-level processing takes place in memory. The only output is an aggregate CSV.

## Inputs and selections

The input comprises DEMO, DELETE, DRUG and INDI in each of the 13 releases from 2023Q2 through 2026Q2. For this table, read AGE, AGE_COD, OCCP_COD and REPORTER_COUNTRY in addition to the DEMO fields in the main input specification. This separate read leaves the six-rule analysis unchanged. No REAC data are needed for these characteristics.

Resolve CASEID duplicates using highest CASEVERSION, latest FDA_DT and highest numeric PRIMARYID, preserving the study tie rules across quarters. Apply the combined deletion lists. Link the remaining versions by source quarter and PRIMARYID to drug and indication rows. S0 includes female reports first received from 12 May 2023 to 30 June 2026. Exposed reports list fezolinetant as a primary or secondary suspect. Comparator reports have no target name in any role. S4 further requires a matching indication anywhere on the same report. All drug and indication comparisons use the same normalized field matches as the primary analysis.

## Reading the CSV

Each row gives one category in one report set. For each field, the categories are mutually exclusive and sum to the complete column denominator. Percentages include missing and unusable values. The two S4 columns repeat reports already counted in S0.

- **Age at event** uses numeric AGE with AGE_COD equal to YR. Age groups use cut points of 40, 50, 60 and 65 years. The last band includes ages through 120. Nonnegative values recorded in decades, months, weeks, days or hours are a separate category. Missing, nonnumeric or negative ages, values over 120 years, and missing or unrecognized units are classified as missing or unusable. No imputation or conversion is applied.
- **Reporter occupation** uses OCCP_COD on the selected report. The source values are MD, PH, HP, CN, LW and blank. HP is reported verbatim. The accompanying ASCII notes list OT for other health professionals, so we do not recode HP as OT.
- **Reporter country** uses REPORTER_COUNTRY. The categories are US, other recorded geographic codes, and blank or COUNTRY NOT SPECIFIED. The value describes the reporter and does not identify the patient's location or the place of the event.
- **Initial receipt** uses INIT_FDA_DT before or on/after 12 September 2024. This is a classification by first receipt. The selected case version can contain later information.
- **Indication** distinguishes reports with no recorded INDI_PT, reports with at least one recorded term but no qualifying term, and reports with any of the four terms defining S4. These terms are HOT FLUSH, MENOPAUSAL SYMPTOMS, MENOPAUSE and NIGHT SWEATS. No linkage to a specific drug is required. All S4 reports meet this condition by design.

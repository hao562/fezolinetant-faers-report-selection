# How the 15 preferred term groups were selected

This summary traces the decisions recorded before and during the S0–S5 comparisons. The identifiers below refer to dated project records.

## 27 August 2026 — Preliminary FAERS screen and group selection

**Screening record FEZO_FS_POS_20260827_V1.** We conducted a preliminary FAERS screen as part of this study to select preferred term (PT) groups for the secondary analysis. We did not submit or publish the results of this screen separately. The screen used female reports dated 12 May 2023 through 31 March 2026 by FDA_DT. It identified fezolinetant as a primary or secondary suspect by word-boundary matching of FEZOLINETANT in DRUGNAME or PROD_AI and of VEOZAH or VEOZA in DRUGNAME. There were 1,674 exposed reports. The 1,980,054 other eligible female reports formed the comparator, which could include fezolinetant in other roles.

Of 16,970 PTs, 53 had at least three exposed reports and a lower 95% confidence limit above 1 for the reporting odds ratio. Setting aside 22 hepatic and eight reporting or product-related terms left 23 PTs. We excluded Hot flush, Night sweats and Menopausal symptoms from grouping because they described the treated condition or treatment target. Feeling abnormal was too nonspecific. These four decisions applied only to grouping.

**Group record FEZO_CAND_20260827_V1.** The remaining 19 PTs formed four two-term groups and 11 single-term groups. Before comparing S0–S5, we selected dream abnormalities, renal function laboratory abnormalities and palpitations for detailed presentation based on reporting evidence from the preliminary screen, potential clinical impact and gaps in the available evidence. Insomnia served as a label-listed reference. Later results did not change group definitions, order or selection.

The [preliminary screening table](early_screen.csv) lists the counts and grouping decisions for the 23 PTs. Counts refer only to the preliminary screen. Use the candidate ID to link included terms to the [15 predefined groups](../config/frozen_candidate_definitions.csv). For a two-term group, a report with both terms counts once. Adding the two PT counts can overstate the group total.

## 30 August 2026 — Selection rules and comparison plan

**Records FEZO_FSPEC_20260830_V1 and S1S5_PLAN_20260830_V1.** We selected the four S4 indications using report counts before examining reaction results for the comparison. After selecting the 15 groups, we specified the six rule sets and the original procedures for comparing the PT lists before running the S0–S5 analysis. The six rule sets were not externally preregistered. S0 used initial receipt, exact normalized drug matches and comparator reports without a matched fezolinetant record in any role. Because the preliminary screen and S0 shared reports, the S0 results for the 15 groups cannot serve as independent confirmation.

## 14 September 2026 — Addition of the second quarter of 2026

**Record FEZO_2026Q2_20260914.** We extended the reporting window through 30 June 2026, retaining the six rules and 15 groups.

## During peer review

The primary analysis now applies all 13 quarterly deletion files and retains Wald intervals. We extended the analysis of list differences to PTs present on an alternative list but absent from S0. For these PTs, we used the S0 results to identify the first applicable category. We also added random subsampling, a restriction by first receipt date, comparisons with conditional exact intervals and a description of S0 and S4 reports. The [archive guide](../README.md) describes where to find these results.

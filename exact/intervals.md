# Post hoc sensitivity analysis of confidence limits

The primary analysis used two-sided 95% log-Wald intervals. The sensitivity analysis used two-sided, equal-tailed, conditional exact 95% intervals for the reporting odds ratio (ROR). We held report membership, the minimum of three exposed reports, PT definitions, exclusions and the 15 predefined groups fixed. Both methods used the unrounded lower limit. Results describe spontaneous reporting patterns and cannot establish clinical risk.

## Reproduce the aggregate interval calculations

Run the following command from the root of the extracted code archive. Replace NEW_DIRECTORY with a new path outside the archive. Base R 4.5.3 with its standard stats and utils packages was used.

```sh
Rscript --vanilla exact/intervals.R --out NEW_DIRECTORY
```

This step uses the supplied four-cell counts. It can be run without the raw data. The inputs are the complete PT matrix and group tables from published_results/ and the early-window counts from revision/results/. Rebuilding the counts from the source files and recreating the paired subsamples are separate steps described in the archive guide.

## Interval construction and checks

For a given PT or group, a and b are exposed reports with and without the event, respectively. The corresponding comparator counts are c and d. The exposed and comparator totals are E = a + b and C = c + d. The total number of reports with the event is K = a + c. Under a candidate odds ratio θ and conditional on both margins, the probability of x exposed reports with the event is proportional to

    choose(E,x) × choose(C,K−x) × θ^x

for max(0,K−C) ≤ x ≤ min(K,E). The lower limit solves Prθ(X ≥ a) = 0.025 and the upper limit solves Prθ(X ≤ a) = 0.025. Both tails include the observed count. At the lower end of the support the interval starts at zero. At the upper end it extends to infinity. A single possible count leaves the parameter unidentifiable. No correction is added to the exact counts. The calculation uses log weights and numerical inversion on the log odds-ratio scale.

The program checks the exact lower-limit decision independently against the central hypergeometric upper tail at θ = 1. A lower limit above 1 corresponds to Pr₁(X ≥ a) < 0.025. This identity allows the same criterion to be applied efficiently to the subsamples. The decision does not use a mid-P approximation or the default two-sided Fisher test P value.

For comparison, the program checks the supplied Wald limits against the log-scale formula with multiplier 1.96. If any cell is zero, 0.5 is added to all four cells only for the Wald estimate and limits. The minimum count always uses the uncorrected a. A change in interval method can change list membership even when the counts do not change.

## Distributed results

The four UTF-8 CSV files under exact/interval_results/ use all13 for the union of 13 quarterly deletion lists. S0–S5 identify the six study rule sets. Early restricts first FDA receipt in both S0 groups to 12 May 2023 through 11 September 2024. Numerical results retain precision for readback. Last-digit differences across computing environments are possible.

| File | Rows | Contents |
|---|---:|---|
| pt_intervals.csv | 1,218 | All individual PTs with a ≥ 3 under each selection, including the two categories excluded from the primary scope. PTs with a < 3 fail the count criterion under both methods. Their counts remain in the source matrices. |
| group_intervals.csv | 204 | All 15 groups and 19 component PTs under S0–S5 for the corrected dataset. A report with more than one PT in a group is counted once in that group. Single-PT groups appear at both levels. |
| overlap.csv | 34 | For each method, the S0 reference row, all 15 unordered pairs among S0–S5, and the comparison of Early with S0. Each list uses the primary PT scope. |
| group_screen.csv | 30 | The six binary group decisions and their sum, n_pass, for each group and method. |

In the interval files, estimable = 1 means the conditional support contains at least two values. Blank limits indicate an unidentifiable parameter. Inf denotes an unbounded upper endpoint. Fields ending in _pass require a ≥ 3 and a lower limit above 1. In pt_intervals.csv, primary_scope = 1 identifies clinical_ae after dictionary exclusions. Fields ending in _in_list require both _pass and primary_scope. The Wald and exact fields refer to separate calculations.

In overlap.csv, reference and selection identify the two lists. Their sizes are reference_size and list_size. Shared and union counts refer to distinct PTs. Lost and added count PTs exclusive to the reference and comparison lists, respectively. Jaccard similarity is the number shared divided by the union. Each comparison uses the same deletion policy and interval method for both lists. The calculations use the counts in each pair, without pooling across rule sets.

The program verifies the row counts for component and group records, the recomputed Wald limits and decisions, agreement between exact inversion and the hypergeometric criterion, and numerical readback of the output files.

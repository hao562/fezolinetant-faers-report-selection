# Random subsampling and receipt-date analyses

The date audit, post hoc random subsampling and earlier-window comparison use the all-quarter deletion files, the S0 report pool and corresponding S4 sample sizes. The primary screen uses log-Wald intervals. Paths refer to the extracted archive.

## Verify supplied aggregates

Run the following commands from the unpacked code archive root. Only the Python standard library is required.

```sh
python revision/verify_aggregates.py --results revision/results
```

These checks cover date totals, early-window four-cell estimates and screening, list comparisons, all draw-level Jaccard fractions, comparisons with S4 and percentile summaries. Reproducing the sampled report sets requires the report-level reconstruction.

## Repeat the analyses

First follow the reconstruction instructions in the archive root README.md. Replace `WORK` with the completed analysis directory. Use a new output directory for each run. Keep the SQLite database, demographics and PT matrix from the same run together. The database must be closed and checkpointed. `code/reproduce.py` performs these steps.

### Primary analysis and Supplementary Figure S2

```sh
python revision/revision_checks.py --db WORK/analysis.sqlite --demographics WORK/retained_demographics.parquet --matrix WORK/results/pt_specification_results.csv.gz --out WORK/postreview
python revision/verify_aggregates.py --results WORK/postreview
python code/compare_revision.py --results WORK/postreview --reference revision/results
python revision/plot_downsampling.py --results WORK/postreview --out WORK/plots
```

Text comparisons include software versions. Use the package versions in `requirements.txt`, particularly NumPy 2.0.2, to reproduce the random stream.

## Reading each results directory

- `date_audit.csv` compares S0 and S5 identifiers by report group, partitions discordant dates and counts earlier-window reports with FDA_DT on or after 12 September 2024. The earlier window restricts initial FDA receipt to 12 May 2023 through 11 September 2024 inclusive. It uses the retained case versions from the complete extract, so it cannot reconstruct what was available at the cutoff.
- `observed_sets.csv` compares S0, S4 and the earlier window with the corresponding full S0 list. Counts ending in `ge_3` use the uncorrected exposed count. `all_pass` counts all PTs meeting both thresholds before scope exclusions. List sizes and overlaps use the primary scope.
- `early_pt_results.csv` includes every PT observed in the corresponding S0 pool. The four counts a, b, c and d represent exposed reports with and without the PT followed by comparator reports with and without it. If a and c are both zero, the estimate is blank. Otherwise, a zero cell triggers addition of 0.5 to all four cells for estimation. The `retained` state means both thresholds were met. List inclusion also requires `primary_scope=1`.
- `downsampling_draws.csv` gives 1,000 draws. Each run starts a NumPy Generator with PCG64 and seed 20261217. Reports are sorted by numeric PRIMARYID. Each iteration samples exposed reports first and comparators second, uniformly without replacement within each group. The next iteration starts with the full pools. All PTs on a selected report stay together. Each draw uses the primary Wald screening criteria and PT exclusions. Integer cross-products compare each unrounded overlap with the observed S4 fraction.
- `downsampling_summary.csv` gives linearly interpolated percentiles. These summarize random sampling from the observed S0 pools at S4 group sizes. The fraction of draws at or below the observed overlap is descriptive and cannot isolate an indication effect.
- `verification.json` lists the software, seed, draw counts, observed comparisons and six draws checked by a separate scalar calculation. Before sampling, the script verifies observed PT counts and screening decisions for S0 and S4 against the corresponding matrix.

`plot_downsampling.py` writes PDF and PNG versions of Supplementary Figure S2. The histogram uses bins of width 1/32 with the lower boundary included. The orange solid line marks the observed S4 overlap and the navy dashed line marks the median across draws.

## Additional post hoc analyses

For Supplementary Table S9, see `exact/intervals.md` and `exact/paired_draws.md` at the archive root. The conditional exact sensitivity analysis uses the same report selections and exposed count threshold. Each draw is evaluated under both methods against the matching full S0 list. The exact screen gave an S4 overlap of 4/27 and an earlier-window overlap of 13/26. None of the 1,000 draws fell below or tied the observed S4 overlap under that screen.

For Supplementary Table S10, see `context/README.md`. This separate description of S0 and its S4 subset uses all 13 deletion lists and additional DEMO fields from the original quarterly files. It makes no statistical adjustment.

# Paired subsamples for Supplementary Table S9

The primary screen uses log-Wald confidence limits. The post hoc comparison changes only the interval criterion for the selected reports. Both methods evaluate the same reports in each draw. Each uses its own full S0 list and observed S4 list from the same dataset.

## Recalculate from aggregate counts

Run from the extracted code archive root with base R (tested with 4.5.3). Replace `CHECK` with an existing writable directory outside the archive. Choose a new output directory for each command.

```sh
Rscript --vanilla exact/paired_draws.R --out CHECK/paired
```

By default the script reads `exact/draw_cells.csv.gz` and `exact/interval_results/pt_intervals.csv`. It takes S4 sample sizes from `observed_sets.csv` and the original Wald checks from `downsampling_draws.csv` under `revision/results/`. The [interval analysis](intervals.md) generates the observed PT lists.

## Regenerate the counts

Use the 65 [source files](../INPUT_SPECIFICATION.md) under `RAW`, Python and NumPy 2.0.2. Supply new output paths outside the archive and the source directory. The following commands also regenerate the observed intervals from the supplied aggregate tables.

```sh
python exact/draw_cells.py --raw RAW --out CHECK/draw_cells.csv.gz
Rscript --vanilla exact/intervals.R --out CHECK/intervals
Rscript --vanilla exact/paired_draws.R --cells CHECK/draw_cells.csv.gz --intervals CHECK/intervals --out CHECK/paired_rebuilt
```

The Python script checks source digests, rebuilds the report pools in memory, and verifies observed S0 and S4 denominators and PT counts against the distributed matrices. Compare the decompressed count files by policy, draw and PT name. The R output corresponds to `exact/draw_results/`.

| Policy | Deletion lists | S0 exposed / comparator | S4 and draw exposed / comparator |
|---|---|---:|---:|
| all13 | Union of all 13 quarters | 1,814 / 2,012,841 | 914 / 3,490 |

The analysis starts a NumPy PCG64 generator with seed 20261217. S0 reports are ordered by numeric PRIMARYID. Each of 1,000 iterations draws exposed reports first and comparators second, without replacement within each group. The next iteration uses the full pools again. All distinct PTs on a report stay together.

## Screening and verification

For each draw, the count file includes every primary-scope PT with at least three exposed reports. It records a and c, the numbers of exposed and comparator reports with the PT. For group sizes E and C, the remaining counts are b = E − a and d = C − c.

The log-Wald screen uses a multiplier of 1.96 and adds 0.5 to all four cells only if a cell is zero. The conditional exact screen uses the original counts. For a two-sided equal-tailed 95% conditional interval, the lower limit exceeds 1 when `phyper(a - 1, E, C, a + c, lower.tail = FALSE) < 0.025`. This evaluates the inclusive upper tail under odds ratio 1. It gives the screening decision without computing both endpoints for every draw.

- `paired.csv` has 2,000 rows, one per method and draw. Jaccard similarity is the number of PTs shared with full S0 divided by the union. The script checks all Wald integer fields against the original draw results and requires absolute Jaccard differences below 1e−14.
- `summary.csv` has two rows. Each reports the observed S0 and S4 sizes and overlap, draw percentiles (R type 7), and counts strictly below or tied with the observed S4 overlap. Comparisons use integer cross-products before rounding.

The draw percentiles describe subsampling at the observed S4 group sizes. They do not estimate an indication effect. Zero draws below or tied with the observed fraction does not imply zero probability.

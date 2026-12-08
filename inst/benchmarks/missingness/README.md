# Cost of gene-specific missing samples

The detector groups genes that share the same observed samples. Each group can reuse its harmonic design and, when permutations are requested, its shuffled bases. This benchmark measures how fitting time changes as the number of groups grows while each gene keeps exactly 22 of 24 measurements.

| Genes | Permutations | 1 mask | 12 masks | 276 masks | 276 vs 1, paired time ratio |
|---:|---:|---:|---:|---:|---:|
| 1,104 | 0 | 0.005 s | 0.008 s | 0.073 s | 14.20× |
| 1,104 | 199 | 0.064 s | 0.075 s | 0.285 s | 4.38× |
| 1,104 | 999 | 0.207 s | 0.240 s | 0.933 s | 4.51× |
| 4,416 | 0 | 0.018 s | 0.022 s | 0.093 s | 5.00× |
| 4,416 | 199 | 0.253 s | 0.261 s | 0.487 s | 1.95× |
| 4,416 | 999 | 0.872 s | 0.888 s | 1.596 s | 1.82× |

Times are medians across five runs. At 999 permutations and 276 masks, each mask served four genes in the smaller panel and 16 in the larger panel. The corresponding throughputs were 1,183 and 2,767 genes per second. For planning a longer run, a pilot that preserves the number of observed-sample patterns and genes per pattern can reflect this setup cost.

## Design

The simulation uses one matrix of independent Gaussian expression values and 24 irregular collection times over 68 hours. The smaller panel uses the first 1,104 of the 4,416 genes. Each size uses the same expression values and timestamps across three missingness patterns.

| Mask arrangement | Distinct masks | Missing measurements per gene |
|---|---:|---:|
| Shared pair of samples | 1 | 2 |
| Disjoint pairs covering all samples | 12 | 2 |
| All possible pairs of samples | 276 | 2 |

Within each arrangement, genes are assigned equally to the available masks in shuffled order. In the 12- and 276-mask cases, each sample loses the same number of observations. In the shared case, two samples are missing from every gene. The design isolates the number of distinct sample sets at fixed dimensions and missing count per gene. Its simulated values and unrestricted permutations support a runtime comparison. Biological rhythms, sample-dependent dropout, and confounding would require separate accuracy studies.

We fit the harmonic model alone (zero permutations) and the ensemble at 199 and 999 permutations, always using a 24-hour period. Five blocks each run the 18 combinations once in a shuffled order after a warm-up. Wall time includes grouping the genes, fitting the models, and adjusting p-values. Data generation, reference regression checks, explicit pre-run garbage collection, and file writing happen outside the timer.

Every timed fit must retain all genes with 22 observations and a finite harmonic p-value. Four fixed genes per case must reproduce a base R first-harmonic regression to within an absolute p-value difference of `1e-10`. When permutations are enabled, rank and omnibus p-values must be finite and lie on the expected Monte Carlo grid for every gene.

## Reproduce

Run this command from the PhaseBrew source checkout.

```sh
Rscript --vanilla inst/benchmarks/missingness/run.R missingness-output
```

The script requires base R. It uses seed 841 for data and missingness, 842 for run order, and 121 for each fit. The [individual runs](results/runs.csv) report run order, observed mask count, fitted family sizes, and elapsed seconds. The [summary](results/summary.csv) reports median wall time, genes per second at that median, and the median of five within-block time ratios against the shared mask at the same size and budget. Timing varies by machine, BLAS and system load. The [environment](results/versions.txt) identifies the measured configuration.

# Synthetic benchmark

The ensemble recovered 85.1% of rhythmic genes in bulk data and 83.0% in cell-type pseudobulks at a Benjamini–Hochberg (BH) threshold of 0.05. Limma-voom had the highest sensitivity and average precision in both assays. All six simulated datasets used a known period, independent specimens and external peak phases for the marker panel.

## Detection results

Each value is an unweighted mean over six simulated datasets. Sensitivity is the proportion of the 48 rhythmic genes called at BH 0.05. False discovery proportion (FDP) is the fraction of calls that were simulated nulls, defined as zero if there were no calls. Average precision measures ranking quality across thresholds and takes ties into account. The log Bayes factor supplies a ranking only.

| Method | Bulk sensitivity | Bulk FDP | Bulk average precision | Pseudobulk sensitivity | Pseudobulk FDP | Pseudobulk average precision |
|---|---:|---:|---:|---:|---:|---:|
| Omnibus permutation test | 85.1% | 3.0% | 0.973 | 83.0% | 4.8% | 0.965 |
| Harmonic F test | 86.8% | 5.3% | 0.976 | 83.3% | 4.7% | 0.969 |
| Rank permutation test | 83.7% | 2.1% | 0.964 | 80.9% | 3.6% | 0.954 |
| Log Bayes factor | — | — | 0.975 | — | — | 0.968 |
| limma-voom | 88.5% | 3.8% | 0.983 | 92.4% | 3.2% | 0.985 |
| MetaCycle LS | 26.0% | 0.0% | 0.976 | 23.6% | 0.0% | 0.969 |

The ensemble's nominal 0.05 test called 4.6% of bulk null genes and 5.5% of pseudobulk null genes before BH adjustment. Per-run pseudobulk FDP ranged from 2.3% to 12.2%. Six datasets give a preliminary picture of variability. The values do not establish an FDR guarantee.

MetaCycle LS ranked genes well and returned conservative p-values in this fixed-period setting. MetaCycle 1.2.1 uses its peak-search false-alarm calculation even when the lower and upper period bounds coincide. The benchmark uses its reported p-values without recalibration. limma-voom uses the raw counts with TMM normalization, precision weights and empirical Bayes variance moderation. The ensemble and MetaCycle LS receive the same log-CPM matrix. Each pipeline receives the same genes, samples, collection times and prespecified period. [MetaCycle](https://doi.org/10.1093/bioinformatics/btw405) · [voom](https://doi.org/10.1186/gb-2014-15-2-r29)

## Held-out specimen phase

| Period | Independent test specimens | Calibrated predictor median absolute circular error | Nearest timed training specimen |
|---|---:|---:|---:|
| 24 hours | 72 | 0.76 hours | 1.38 hours |
| 29.5306 days | 72 | 1.02 days | 1.58 days |

For each dataset, the 36 timed bulk specimens supplied training expression for 24 known sinusoidal markers. A further 24 specimens were drawn independently at phases stratified across the full cycle. Each specimen used its own total-count normalization. The calibrated predictor received the markers' true peak phases and learned their levels and amplitudes exclusively from the training specimens. The baseline assigned the collection phase of the closest training specimen, using Euclidean distances on the same markers after training-only gene standardization. The reported error is the shortest distance around the cycle. The two periods use the same generator scaled to different time units. Practical phase accuracy also depends on how well the marker panel and reference cohort transfer.

## Simulation design

- Seeds 9011–9016 alternate between 24 hours and 29.5306 days. Sixteen unevenly spaced times cover approximately 2.5 cycles. Each run has seven timepoints with three specimens, six with two, and three with one. Replicate counts are shuffled across times.
- Among 160 genes, 24 follow sinusoids, 24 a smooth peaked waveform proportional to exp(2 cos(angle)), and 112 have constant expected absolute abundance. Rhythmic genes have random phases and log2 half-ranges of 0.45–1.30. Bulk counts have gene-specific negative-binomial dispersion and specimen-specific sequencing depth. As with real counts, library normalization estimates relative abundance.
- The single-cell generator draws two cell types with a shared gene-by-specimen random effect and variable per-cell library depth. Type A carries the rhythm. Exactly two specimens have zero type-A cells, leaving 34 observed type-A pseudobulks. Each remaining specimen supplies 14–40 type-A cells. The detector and comparators each analyze the same summed count matrix for type A.
- The omnibus and rank tests use 999 permutations per gene. Gene-level BH is applied separately within each dataset and method. No genes are filtered. The simulation assumes independent specimens, accurate collection times, a stable common period, and missing replicates unrelated to gene expression. Real-data transfer, period searches, repeated measures and misspecified reference panels require separate validation.

## Reproduce

From the package source directory, run the following command with R, Matrix, edgeR, limma and MetaCycle installed.

```sh
Rscript --vanilla inst/benchmarks/run.R benchmark-output
```

The output directory contains the sampling schedule, per-run detection metrics, circular errors for individual test specimens and dependency versions. The [recorded results](results) were committed with package version 0.1.0. The script regenerates all count matrices from the seeds.

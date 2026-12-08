# Mouse liver RNA-seq holdout

The calibrated marker predictor estimated collection time in six held-out control livers with a median absolute circular error of 1.18 hours. A second analysis withheld all specimens at two clock times. Its median error at those previously unseen times was 0.90 hours. A nearest-reference predictor performed best by median error when transferring to high-fat-fed animals on the original six-time grid.

## Study and blinding

Quagliarini et al. collected liver tissue from male mice on a control or high-fat diet at six Zeitgeber times, four hours apart. We used the public gene-level count matrix supplied by compareRhythms, comprising 37,310 features and three specimens per diet and collection time. Sample names encode diet, collection time and replicate. [Original study](https://doi.org/10.1016/j.molcel.2019.10.007) · [GEO GSE108688](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108688) · [Count matrix documentation](https://bharathananth.github.io/compareRhythms/reference/high_fat_diet_rnaseq.html)

This retrospective analysis masks test labels from both predictors. In the primary split, normal-chow replicates 1 and 2 at all six times trained the model. Replicate 3 at each time and all high-fat-fed specimens were held out. In a separate analysis, all control specimens at ZT8 and ZT20 were held out and the remaining four times trained a fresh model. Test specimens were shuffled and given neutral IDs before prediction. Training times and independent, per-specimen library sizes were the only timing and normalization information available to the predictor.

For each split the fixed recipe retained genes expressed at one CPM or more in at least half the training specimens. It fitted a 24-hour harmonic test and selected the four lowest p-values in each four-hour bin of fitted peak times. The calibrated predictor used these 24 training-derived markers and peak times with gene-specific levels and amplitudes calibrated on the training specimens. The comparator used the same markers and assigned the collection time of the nearest training specimen in standardized expression space. Test labels entered only scoring, using the shortest distance around a 24-hour circle.

| Held-out specimens | n | Calibrated predictor median error | Nearest-reference median error | Calibrated predictor mean error | Nearest-reference mean error |
|---|---:|---:|---:|---:|---:|
| Normal chow, third specimen at each trained time | 6 | 1.18 h | 2.00 h | 1.16 h | 2.00 h |
| High fat, all specimens at trained times | 18 | 1.80 h | 0.00 h | 1.64 h | 1.33 h |
| Normal chow, previously unseen ZT8 and ZT20 | 6 | 0.90 h | 4.00 h | 0.90 h | 4.00 h |

The discrete nearest-reference predictor benefits from the shared sampling grid in the diet-transfer experiment. For unseen ZT8 and ZT20 its nearest possible answer is four hours away. The two analyses reuse the public cohort with different splits. Their error estimates should be read separately. The endpoint is collection time under entrainment. Internal oscillator phase, free-running rhythms, transfer between studies and circalunar timing require different validation data.

## Replication of gene-level rhythms

The 12 control training specimens also supplied rankings for the voom, ensemble and harmonic detectors. All three considered 14,824 eligible features after filtering with training data. The top 100 included ties at the cutoff. For each selected gene, the fitted first-harmonic phase predicted a waveform at the six independent control collection times. The score is the Pearson correlation between this prediction and the held-out expression profile. With six observations per gene, these correlations describe waveform reproducibility. Biological truth labels for detection power or false discoveries are unavailable.

At the 100th rank, voom selected 100 genes (median held-out correlation 0.914) and the ordinary harmonic model selected 100 (0.894). With 999 permutations, the ensemble tied across the cutoff and retained 291 (0.772). Comparing 291 genes for every method yielded median correlations of 0.858 for voom, 0.833 for harmonic regression and 0.772 for the ensemble. The metric favors first-harmonic shapes and does not assess reproduction of higher harmonics.

## Reproduce

Run from a PhaseBrew checkout with compareRhythms, limma and edgeR installed. The count matrix is read from compareRhythms. The repository contains the benchmark code and derived results.

```sh
Rscript --vanilla inst/benchmarks/biological/run.R biological-output
```

The [outputs recorded with package version 0.2.0](results) include individual phase predictions, marker panels, circular errors, gene-level replication summaries and dependency versions.

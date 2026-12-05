# Predicting mouse liver collection time with PhaseBrew and tauFisher

We trained both methods on the same timed normal-chow mouse liver RNA-seq specimens from GSE108688. We predicted collection time on held-out RNA-seq specimens and on a second study's liver microarrays (GSE52333). The external transfer used zero labeled target specimens. All times and errors are in hours on a 24-hour clock. [Per-specimen predictions](results/predictions.csv) · [Summary](results/summary.csv) · [Paired error plot](results/paired-errors.png)

| Held-out specimens | PhaseBrew median absolute error | tauFisher median absolute error | Within 2 hours, PhaseBrew / tauFisher |
|---|---:|---:|---:|
| RNA-seq, normal chow, one replicate per time per fold | 1.24 | 1.00 | 14/18 · 18/18 |
| RNA-seq, high fat, trained on normal chow | 1.69 | 1.00 | 13/18 · 17/18 |
| External microarrays, normal chow | 5.34 | 2.00 | 3/18 · 9/18 |
| External microarrays, high fat | 5.70 | 3.50 | 3/18 · 8/18 |

These are complete workflows, including training-only marker selection. tauFisher had lower median error in all four comparisons. PhaseBrew's marker levels and amplitudes depend on expression scale. Carrying these directly from log CPM to RMA intensities stresses that assumption. In a separate experiment that supplied labeled target arrays to recalibrate PhaseBrew, its errors were smaller. Those results use a different information budget. [Target-calibrated transfer results](../liver-transfer/README.md)

## What each model saw

Each study has three specimens at six collection times under each diet. Replicate holdout omits one specimen at every time, fits on the other 12 normal-chow RNA-seq samples, and rotates across the three replicate indices. For the other three rows, one model per method was frozen using all 18 normal-chow RNA-seq specimens. Each target has predictions from the same fitted models. The folds share training specimens. The reference label is collection time under entrainment. These studies provide one external target series and six time-of-day labels. [GSE108688](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108688) · [GSE52333](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52333)

Both methods start with the same 21,022 unambiguous genes matched by Ensembl ID. Each training fold retains genes with at least one CPM in at least half the training samples. The full training fold retained 11,020 genes. Only assay identifiers are used to establish overlap. RNA-seq CPM uses the full library total for each specimen independently. The arrays were already jointly RMA-normalized in the source data. We passed anonymous target columns to both predictors and missing values for tauFisher's required test-time argument. Scoring uses `abs((predicted - observed + 12) %% 24 - 12)`. [Fold sizes and fitted model diagnostics](results/fits.csv)

- **PhaseBrew** selects the four strongest first-harmonic associations in each four-hour peak-time bin. All 24 peak times, marker baselines and amplitudes are estimated on training RNA-seq using log₂(CPM + 0.5). For external prediction, the fitted model receives the supplied log₂ RMA values.
- **tauFisher** uses the upstream JTK-Cycle workflow for rhythmic gene selection. In each fold we use tauFisher's `run_metacycle()` followed by `find_periodic_genes()` with the JTK p-value threshold of 1, as in its cross-study vignette. Upstream code selects up to ten top rankings (including ties) and adds qualifying canonical clock genes. Nine [MGI identifier mappings](clock-symbols.csv) permit lookup by mouse symbol, including BMAL1, also known as ARNTL. Following the vignette, replicate indices are represented as successive 24-hour blocks with times ordered within each block. This encoding supplies the upstream method with evenly spaced times. The replicate indices denote separate specimens. We call `train_tauFisher()` with five Fourier basis functions and `test_tauFisher()` with the fitted model. The upstream functions log-transform inputs internally, so they receive linear CPM or exponentiated RMA intensities. tauFisher returns integer-hour predictions. The recorded multinomial fits all converged. [Upstream implementation](https://github.com/micnngo/tauFisher/tree/98e736980530474dfc0a58b1c7621fc53cc976a1) · [Mouse Genome Informatics](https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt) · [tauFisher paper](https://doi.org/10.1038/s41467-024-48041-6)

We also gave PhaseBrew exactly the genes chosen by tauFisher in each fold and estimated their peak times and calibration on the same training specimens. On this shared panel, PhaseBrew's median error was 0.93 h on the held-out chow RNA-seq replicates, 1.72 h on high-fat RNA-seq, and 5.29 h and 5.71 h on the external chow and high-fat arrays. Thus using tauFisher's genes alone did little to close the external transfer gap. The `method` column identifies the predictor and `panel` identifies the marker selection procedure. [Training markers and peak estimates](results/markers.csv) · [Independent SCN pseudobulk comparison](../taufisher-scn/README.md)

## Reproduce

From the package checkout, install the two external packages at the recorded revisions in a library visible to R and run the script. The driver uses the PhaseBrew source in the checkout. The upstream tauFisher implementation sets its own seed (12345) during training. [Dependency versions](results/versions.txt)

```r
remotes::install_github("bharathananth/compareRhythms@de420466294d6869d4c291447ddf96ef6fc4e5d3")
remotes::install_github("micnngo/tauFisher@98e736980530474dfc0a58b1c7621fc53cc976a1")
```

```sh
Rscript --vanilla inst/benchmarks/taufisher/run.R taufisher-output
```

To redraw the paired-error figure from the recorded liver and SCN predictions, run the following command from the checkout root.

```sh
Rscript --vanilla inst/benchmarks/taufisher/plot-errors.R paired-errors.png
```

# Predicting mouse liver collection time with PhaseBrew and tauFisher

We trained both methods on the same timed normal-chow mouse liver RNA-seq specimens from GSE108688. We predicted collection time on held-out RNA-seq specimens and on a second study's liver microarrays (GSE52333). The external transfer used zero labeled target specimens. All times and errors are in hours on a 24-hour clock. [Per-specimen predictions](results/predictions.csv) · [Summary](results/summary.csv) · [Paired error plot](results/paired-errors.png)

| Held-out specimens | PhaseBrew calibrated | PhaseBrew within specimen | tauFisher |
|---|---:|---:|---:|
| RNA-seq, normal chow, one replicate per time per fold | 1.24 h (14/18) | 0.67 h (18/18) | 1.00 h (18/18) |
| RNA-seq, high fat, trained on normal chow | 1.69 h (13/18) | 1.75 h (12/18) | 1.00 h (17/18) |
| External microarrays, normal chow | 5.34 h (3/18) | 1.21 h (11/18) | 2.00 h (9/18) |
| External microarrays, high fat | 5.70 h (3/18) | 3.39 h (5/18) | 3.50 h (8/18) |

Entries give median absolute circular error and, in parentheses, the number of predictions within two hours out of all targets. All five combinations of method and marker panel returned every prediction. Both PhaseBrew modes used the same markers, selected on the training data. The within-specimen mode reduced the median array error in both diets. For high-fat arrays, it placed five of 18 samples within two hours and tauFisher placed eight within two hours. These cohorts motivated development of the within-specimen option, so the results measure a retrospective comparison. A separate experiment supplied labeled target arrays to recalibrate the original estimator. [Target-calibrated transfer results](../liver-transfer/README.md)

## What each model saw

Each study has three specimens at six collection times under each diet. Replicate holdout omits one specimen at every time, fits on the other 12 normal-chow RNA-seq samples, and rotates across the three replicate indices. For the other three rows, one model per method was frozen using all 18 normal-chow RNA-seq specimens. Each target has predictions from the same fitted models. The folds share training specimens. The reference label is collection time under entrainment. These studies provide one external target series and six time-of-day labels. [GSE108688](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108688) · [GSE52333](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52333)

Both methods start with the same 21,022 unambiguous genes matched by Ensembl ID. Each training fold retains genes with at least one CPM in at least half the training samples. The full training fold retained 11,020 genes. Only assay identifiers are used to establish overlap. RNA-seq CPM uses the full library total for each specimen independently. The arrays were already jointly RMA-normalized in the source data. We passed anonymous target columns to both predictors and missing values for tauFisher's required test-time argument. Scoring uses `abs((predicted - observed + 12) %% 24 - 12)`. [Fold sizes and fitted model diagnostics](results/fits.csv)

- **PhaseBrew** selects the four strongest first-harmonic associations in each four-hour peak-time bin. The calibrated mode fits each marker's baseline and amplitude on training log₂(CPM + 0.5). The within-specimen mode centers and scales expression across the selected markers separately in each training or target specimen. It learns the harmonic changes in these relative marker profiles from the same training times. Both modes receive the supplied log₂ RMA values for external prediction.
- **tauFisher** uses the upstream JTK-Cycle workflow for rhythmic gene selection. In each fold we use tauFisher's `run_metacycle()` followed by `find_periodic_genes()` with the JTK p-value threshold of 1, as in its cross-study vignette. Upstream code selects up to ten top rankings (including ties) and adds qualifying canonical clock genes. Nine [MGI identifier mappings](clock-symbols.csv) permit lookup by mouse symbol, including BMAL1, also known as ARNTL. Following the vignette, replicate indices are represented as successive 24-hour blocks with times ordered within each block. This encoding supplies the upstream method with evenly spaced times. The replicate indices denote separate specimens. We call `train_tauFisher()` with five Fourier basis functions and `test_tauFisher()` with the fitted model. The upstream functions log-transform inputs internally, so they receive linear CPM or exponentiated RMA intensities. tauFisher returns integer-hour predictions. The recorded multinomial fits all converged. [Upstream implementation](https://github.com/micnngo/tauFisher/tree/98e736980530474dfc0a58b1c7621fc53cc976a1) · [Mouse Genome Informatics](https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt) · [tauFisher paper](https://doi.org/10.1038/s41467-024-48041-6)

We also gave both PhaseBrew modes exactly the markers chosen by tauFisher in each fold. On this shared panel, the median errors for calibrated / within-specimen prediction were 0.93 / 0.65 h on held-out chow RNA-seq, 1.72 / 1.53 h on high-fat RNA-seq, 5.29 / 2.24 h on external chow arrays and 5.71 / 3.32 h on external high-fat arrays. The prediction tables label the original calibrated method `PhaseBrew` and the new mode `PhaseBrew within-specimen`. The `panel` column identifies the marker selection procedure. [Training markers and peak estimates](results/markers.csv) · [Independent SCN pseudobulk comparison](../taufisher-scn/README.md)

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

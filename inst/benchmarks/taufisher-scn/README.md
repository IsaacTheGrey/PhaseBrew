# Predicting collection phase in mouse SCN pseudobulks

We trained on 18 normal-chow bulk suprachiasmatic nucleus (SCN) profiles and predicted the collection phase of 12 single-cell pseudobulks from another study. All five configurations returned a prediction for every target. Errors are the shortest distances around a 24-hour clock. [Per-profile predictions](results/predictions.csv) · [Summary](results/summary.csv)

| Method | Bulk marker panel | Median error | Mean error | Within two hours |
|---|---|---:|---:|---:|
| PhaseBrew calibrated | 24 phase-balanced genes | 5.07 h | 5.09 h | 3/12 |
| PhaseBrew within specimen | Same 24 phase-balanced genes | 4.89 h | 4.88 h | 2/12 |
| PhaseBrew calibrated | 20 upstream JTK genes | 3.17 h | 4.28 h | 3/12 |
| PhaseBrew within specimen | Same 20 upstream JTK genes | 1.98 h | 1.92 h | 6/12 |
| tauFisher | Same 20 upstream JTK genes | 1.50 h | 1.58 h | 10/12 |

tauFisher gave the lowest median error on these pools. PhaseBrew's within-specimen mode changed the median error by less than 0.2 h on the native panel, and reduced the median from 3.17 h to 1.98 h on the upstream JTK panel. The earlier evaluation of these profiles helped motivate the new mode. The matrix has one whole-tissue pool per collection and lacks cell-type and animal identifiers. The 12 collections cover six distinct phases twice. Individual-cell timing and donor-level accuracy require different samples.

## Data and timing

Both methods used the public files in tauFisher 1.0.0. The source bulk study has three replicates at each of ZT0, 4, 8, 12, 16 and 20. The target columns are CT14 to CT58 at four-hour intervals. We took the reported ZT and CT origins as aligned and evaluated the labels modulo 24, without estimating a phase offset from the targets. Differences between a light-entrained source and a constant-dark target can contribute to the errors. The recorded outcome is collection phase. [Bulk study and expression file](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157077) · [Target study](https://doi.org/10.1038/s41593-020-0586-x)

The upstream target filename is `GSE132608_scn_pseudobulk.RData`. The time-course GEO subseries is GSE117295. GSE132608 is a separate subseries with one 10x sample under the same superseries. For a provenance check, we summed the 6,563 cell-barcode columns in the original GSE117295 CT14 file. All 25,252 nonzero gene totals matched the bundled CT14 profile exactly. [Upstream vignette](https://github.com/micnngo/tauFisher/blob/98e736980530474dfc0a58b1c7621fc53cc976a1/vignettes/MultipleDatasets.Rmd) · [Time-course accession](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117295) · [CT14 matrix and sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3290582) · [Related subseries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118404)

## Model inputs

We averaged duplicate upper-case bulk gene symbols, set missing entries in the bundled pseudobulks to zero as in the upstream vignette, and matched assayed symbols. Target columns were shuffled and assigned anonymous IDs. Neither training nor panel selection used target labels or fitted parameters from the target cohort.

- **tauFisher.** The upstream `find_periodic_genes()` function used the bundled full-training MetaCycle JTK results (`thres = 1`) and assayed target gene names. We followed the upstream example with linear bulk FPKM and pseudobulk totals, `train_tauFisher(nrep = 3, numbasis = 5)`, and `test_tauFisher()`. The training times interleave replicates as successive 24-hour cycles. The predictor applies its own log transform and within-sample scaling. It received missing values for its `test_time` argument. Reversing the target order gave the same predictions. [tauFisher paper](https://doi.org/10.1038/s41467-024-48041-6)
- **PhaseBrew.** Before subsetting markers, we divided each complete expression column by its sum, multiplied by one million, and applied a log2 transform with offset 0.5. This gives per-million relative abundance from bulk FPKM and CPM from pooled counts. For the phase-balanced panel, we required at least one relative unit per million in half the training profiles and selected four genes per four-hour peak bin by the training harmonic p-value. In the shared-panel comparison we used the same 20 JTK genes as tauFisher. The calibrated mode used marker peaks, levels and amplitudes fitted on bulk. The within-specimen mode standardized expression across the same panel separately in each bulk or pooled specimen and used only the bulk collection times to learn the relative marker profiles. [Markers and fitted bulk peak times](results/markers.csv)

## Reproduce

Install the exact publication-package revision in R. The benchmark uses its exported training and prediction functions and its bundled data. [Pinned source](https://github.com/micnngo/tauFisher/tree/98e736980530474dfc0a58b1c7621fc53cc976a1) · [Recorded versions and input checksums](results/versions.txt)

```r
remotes::install_github("micnngo/tauFisher@98e736980530474dfc0a58b1c7621fc53cc976a1",
                        upgrade = "never", build_vignettes = FALSE)
```

Run from the PhaseBrew checkout.

```sh
Rscript --vanilla inst/benchmarks/taufisher-scn/run.R taufisher-scn-output
```

## Marker detection in the original CT14 cells

We checked how often the frozen mouse SCN panels had measurable expression in individual cells from one collection. The 6,563 barcodes are from the same raw CT14 matrix used to verify the pseudobulk totals above. We counted a marker as detected with at least one UMI. We also ran the within-specimen predictor with the original bulk reference and log2(CPM + 0.5) preprocessing on every barcode. We then scored the same cells with `infer_cell_phase()`, using its log1p(CP10k) transform in the targets and matching per-10,000 log-transformed bulk reference. Its default three-marker threshold illustrates the effect of screening cells before scoring. [Raw CT14 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3290582)

| Frozen panel | Median markers detected | Cells scored at ≥3 detected | Computable phases before screening | Computable phases with fewer than 3 detected |
| --- | ---: | ---: | ---: | ---: |
| Phase-balanced (24) | 2 | 1,826 / 6,563 (27.8%) | 5,194 | 3,368 |
| Upstream JTK (20) | 1 | 552 / 6,563 (8.4%) | 3,576 | 3,024 |

A single detected marker and 19 observed zeros often sufficed to produce a numerical phase for the JTK panel. The raw detection count quantifies how much of the panel the assay captured in each cell. This single collection supplies neither individual-cell clock labels nor an estimate of accuracy across collection times. The package's single-cell vignette shows how to retain low-detection barcodes in the results with missing phases.

To reproduce, download the original CT14 CSV from the sample record. Run from the repository root with the pinned tauFisher installed. Alternatively pass the path to its `GSE157077_mouse_scn_control.tsv` file as the second argument.

```sh
Rscript --vanilla inst/benchmarks/taufisher-scn/check-single-cells.R /path/to/CT14.csv.gz
```

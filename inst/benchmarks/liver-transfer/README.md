# Collection-time prediction across two mouse liver studies

A 24-marker panel selected in normal-chow RNA-seq predicted collection time in a separate microarray study with a median absolute error of **2.11 h on normal chow and 3.59 h on high fat** after target-platform calibration. On high fat, none of the 18 array predictions came within two hours. Relearning the panel on the target arrays brought the medians to 0.74 h and 0.73 h, respectively. All errors are shortest distances around a 24-hour circle. [Per-sample predictions](results/predictions.csv) · [Results by diet and method](results/summary.csv)

## Transfer between studies and assays

The source is liver RNA-seq from Quagliarini et al. (GSE108688). The target is an independently collected liver microarray series from Eckel-Mahan et al. (GSE52333). Each study includes three expression profiles per diet at each of ZT0, 4, 8, 12, 16 and 20, giving 36 profiles per study. We used the expression matrices packaged by compareRhythms. The array matrix was jointly RMA-normalized before the benchmark splits, so array evaluation includes that shared preprocessing. [RNA-seq study](https://doi.org/10.1016/j.molcel.2019.10.007) · [GSE108688](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108688) · [Microarray study](https://doi.org/10.1016/j.cell.2013.11.034) · [GSE52333](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52333)

| Model on GSE52333 | Normal chow median (n = 18) | High fat median (n = 18) | Same-panel nearest median, chow / high fat |
|---|---:|---:|---:|
| RNA markers, peak times and expression calibration carried over directly | 5.34 h | 5.70 h | 6.00 / 6.00 h |
| RNA markers and peak times, expression calibrated on timed arrays | 2.11 h | 3.59 h | 4.00 / 4.00 h |
| Markers, peak times and expression calibration all fitted on timed arrays | 0.74 h | 0.73 h | 4.00 / 4.00 h |

For the first two rows, we froze both marker identities and peak times using all 18 normal-chow RNA-seq samples. After removing Ensembl version suffixes and discarding ambiguous IDs, 21,022 genes matched across assays. Of these, 11,020 reached at least one CPM in at least half the training samples. A 24-hour harmonic fit ranked these genes by p-value, breaking ties by gene ID. The four best genes per four-hour peak-phase bin formed the panel. [Frozen marker panel](results/source-panel.csv)

The first row measures direct transfer from log2(CPM + 0.5) to log2 RMA intensities, using only RNA reference profiles. The other two rows use 15 timed arrays from the target diet to train each fold and hold out all three arrays at the sixth collection time. Calibration estimates each marker's expression level and amplitude given its peak time. In the second row, 24 markers had positive estimable amplitudes in every normal-chow fold and 21–24 did so across high-fat folds. In the third row, gene selection and peak estimation also use the 15 training arrays, starting from the same 21,022 shared genes.

Both predictors receive the same usable markers in each fold. The comparator returns the time of the nearest training specimen in Euclidean expression distance after dividing by each marker's training standard deviation. It can only return observed reference times. Withhold an entire time on this grid and its smallest possible error is four hours. When using the RNA reference directly, all six times are available. The different studies, expression scales and diets change together in parts of this comparison, so errors reflect their combined effects.

The per-time table gives three observations per diet, method and collection time. For the frozen panel calibrated on arrays, normal-chow median error ranged from 0.87 h at ZT0 to 3.17 h at ZT12. High-fat median error ranged from 2.89 h at ZT20 to 4.37 h at ZT12. [Errors by collection time](results/by-time.csv)

## Interpolation and transfer within the RNA-seq study

The within-study fits use the full 37,310-feature RNA matrix and select a fresh 24-marker panel exclusively on the training samples. Each RNA library has its own normalization factor. The table gives median errors in hours for each target diet, with 18 distinct samples per analysis. In the replicate holdout, each fold omits the same replicate index at all six collection times. The time holdout instead omits every sample at one time. The diet-transfer fit trains on all 18 samples of the other diet.

| Holdout in GSE108688 | Calibrated predictor, chow / high fat | Same-panel nearest, chow / high fat |
|---|---:|---:|
| One replicate index, training times available | 1.27 / 0.67 h | 0.00 / 0.00 h |
| One collection time, training times four hours away | 1.57 / 0.52 h | 4.00 / 4.00 h |
| Other diet on the same six-time grid | 1.23 / 1.69 h | 0.00 / 0.00 h |

Each method scores a given sample once per analysis. The rows reuse samples and folds have overlapping training sets. The endpoint is labeled time of collection under entrainment. These two studies provide one external target study and six grid times. Independent measurements of internal oscillator phase and denser sampling would address different questions. [Interval coverage on held-out arrays](intervals.md)

## Reproduce

Install the compareRhythms data package and run from the PhaseBrew checkout. The recorded run used analysis package version 0.3.5 and compareRhythms 1.5.1. Targets are passed to both predictors under anonymous column names, then joined back to their collection-time labels for scoring. [Data package revision](https://github.com/bharathananth/compareRhythms/tree/de420466294d6869d4c291447ddf96ef6fc4e5d3) · [Recorded versions and feature counts](results/versions.txt)

```sh
Rscript --vanilla inst/benchmarks/liver-transfer/run.R liver-transfer-output
```

# How often did the interval contain the collection time?

At nominal 90% coverage, the interval contained the collection time for 33 of 36 held-out mouse liver arrays. The median interval spanned 11.81 hours of a 24-hour day. All three misses occurred among high-fat-fed mice. [Results by diet and collection time](results/intervals-summary.csv)

| Nominal level | Normal chow covered | High fat covered | Overall covered | Median width | Full circles |
|---|---:|---:|---:|---:|---:|
| 80% | 17/18 | 14/18 | 31/36 | 10.59 h | 0/36 |
| 90% | 18/18 | 15/18 | 33/36 | 11.81 h | 0/36 |
| 95% | 18/18 | 18/18 | 36/36 | 24.00 h | 36/36 |

## What was held out

The 24 marker identities and peak times came from 18 normal-chow RNA-seq livers in GSE108688. The separate target study, GSE52333, supplied 36 microarrays, with three specimens for each combination of diet and four-hour collection time. Array expression was available as a jointly RMA-normalized matrix. Preprocessing therefore used the whole target series before these splits. [RNA-seq study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108688) · [Microarray study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52333)

In each fold, 12 timed arrays set the marker levels and amplitudes on the target platform. A separate set of 12 labeled arrays calibrated the interval widths. The last 12 arrays received anonymous IDs for prediction. Each set contained one specimen at every diet and time combination. Rotating these roles by the supplied replicate index scored each array exactly once at each nominal level. The same specimens and phase predictions appear in all three rows above. [Specimen predictions and split assignments](results/intervals-predictions.csv)

With 12 calibration scores, the 90% split-conformal cutoff is the largest observed score. At 95%, the required 13th score exceeds the sample size, so the procedure returns the full cycle. The 100% observed coverage in that row conveys no information about time of day. The folds reuse reference and calibration specimens. The coverage counts describe collection-time prediction on this six-time, two-diet grid. Accuracy against an independently measured internal phase remains untested.

## Reproduce

From the package root, with compareRhythms installed, run the following command.

```sh
Rscript --vanilla inst/benchmarks/liver-transfer/intervals.R liver-transfer-output
```

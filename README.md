# PhaseWeave

An R package to detect rhythmicity and phase.

PhaseWeave tests whether gene expression varies with the phase of a prespecified biological cycle. Supply the period in the same units as elapsed collection time. For example, use 24 with times in hours for a daily rhythm, or the duration of your experimental lunar cycle with times in days. A second function estimates the internal phase of an unknown specimen from a calibrated panel of rhythmic genes.

## Install and try it

With access to the repository, use `remotes::install_github("IsaacTheGrey/PhaseWeave")`. Alternatively, install the source archive with `R CMD INSTALL PhaseWeave_0.1.0.tar.gz`. From a source checkout, run `R CMD INSTALL .` in the package directory. Base R handles dense matrices. Install Matrix to work with sparse single-cell counts.

```r
library(PhaseWeave)
time <- c(0, 0, 3.5, 7, 7, 12, 16, 20, 24, 27.5, 32, 37, 43, 48)
set.seed(14)
expr <- rbind(
  early = 6 + cos(2 * pi * (time - 2) / 24) + rnorm(length(time), sd = 0.15),
  late  = 8 + cos(2 * pi * (time - 17) / 24) + rnorm(length(time), sd = 0.20),
  flat  = 4 + rnorm(length(time), sd = 0.25)
)
result <- detect_rhythms(expr, time, period = 24)
result[, c("gene", "amplitude", "phase", "q_omnibus", "status")]
```

## From RNA-seq counts

For bulk counts, give each biological specimen its own column. Start from the full expression matrix when estimating library sizes. Read-depth normalization with `normalize_counts()` returns log2(CPM + 0.5). A variance-stabilized or composition-normalized expression matrix can also be supplied directly. Fit the experimental groups separately when their rhythmic responses may differ.

```r
# counts: genes x specimens. samples: one row per biological specimen.
stopifnot(!anyDuplicated(samples$sample_id),
          all(colnames(counts) %in% samples$sample_id))
meta <- samples[match(colnames(counts), samples$sample_id), , drop = FALSE]
bulk <- detect_rhythms(normalize_counts(counts), meta$time, period = 24)

# cell_counts: raw genes x cells. Cell barcodes are rownames(cell_metadata).
pb <- pseudobulk_counts(cell_counts, cell_metadata, sample_col = "sample_id",
                        time_col = "time", cell_type_col = "cell_type")
by_type <- split(seq_len(ncol(pb$counts)), pb$samples$cell_type)
cell_type_results <- lapply(by_type, function(i) {
  detect_rhythms(normalize_counts(pb$counts[, i, drop = FALSE]),
                 pb$samples$time[i], period = 24)
})
```

A missing replicate is simply absent. An unobserved cell type in a specimen contributes no column. An observed gene count of zero stays in the matrix. Each cell-type fit has its own gene-level multiple-testing adjustment. For a study-wide gene-by-cell-type claim, adjust the raw p-values across the planned family.

## What the detector reports

- A partial F test for the fundamental sine/cosine pair, plus its amplitude and peak time relative to time zero.
- A permutation test on expression ranks using up to two harmonic pairs. This can capture sharper peaks and two peaks per supplied cycle.
- A natural log Bayes factor from Gaussian models with one or two harmonic pairs. Positive values favor a rhythmic alternative under the specified prior.
- A combined p-value calibrated by recomputing all three scores on shared permutations, with a BH-adjusted value in `q_omnibus`. The methods share the same observations and harmonic basis. Their agreement provides correlated evidence.

Supply biological replicates at their actual timestamps. Conditional permutation tests require exchangeable specimens within each block and nuisance profile. The `blocks` argument restricts shuffling. A repeat sample from the same animal can retain serial dependence even after adjusting for the animal. See `?detect_rhythms` for covariate, missing-value and status handling. The default 999 permutations gives a minimum p-value of 0.001. For genome-wide testing plan sufficient permutations for the intended BH threshold and number of discoveries. The reported phase describes the fundamental and can be poorly determined for two-peaked rhythms.

## Predict an unknown specimen's phase

Marker peak times and the training times must use the same units and phase origin. For one unknown specimen, expression needs a reference level and scale for each marker. Use independent, timed expression from the same tissue or cell type on a comparable scale. Alternatively, supply calibrated named `baseline` and `amplitude` vectors. For data already expressed in baseline-subtracted, amplitude-scaled units, supply zeros and ones respectively.

```r
peaks <- c(a = 1, b = 7, c = 13, d = 19)
wave <- function(t) 5 + cos(2 * pi * outer(peaks, t, "-") / 24)
reference_time <- c(0, 0, 4.5, 9, 13, 19, 25, 31, 40)
reference <- wave(reference_time)
target <- wave(23)
infer_phase(target, peaks, reference_expression = reference,
            reference_time = reference_time)
# phase = 23, n_genes = 4
```

The output gives a phase in [0, period), the usable marker count, fitted signal strength, residual error and a diagnostic for marker phase coverage. Hold out target specimens when choosing markers and estimating reference parameters.

## Evidence and scope

The [methods review](inst/review.md) connects existing detectors and phase estimators to the package design. The [synthetic benchmark](inst/benchmarks/README.md) compares the package with limma-voom and the Lomb–Scargle component of MetaCycle, with code, seeds and per-run results. In the installed package locate these files with `system.file("review.md", package = "PhaseWeave")` and `system.file("benchmarks", package = "PhaseWeave")`.

Version 0.1.0 tests one specified period at a time. Screening several candidate periods needs an additional multiplicity adjustment. The single-cell workflow estimates rhythms of cell-type populations across specimens. The current validation covers simulations with known periods and independent specimens.

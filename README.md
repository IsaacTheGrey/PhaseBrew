# PhaseBrew

An R package to detect rhythmicity and phase. PhaseBrew was called PhaseWeave through version 0.5.0. In existing R scripts, replace `library(PhaseWeave)` with `library(PhaseBrew)` and change namespace calls to `PhaseBrew::`.

PhaseBrew tests whether gene expression varies with the phase of a prespecified biological cycle. Supply the period in the same units as elapsed collection time. For example, use 24 with times in hours for a daily rhythm, or the duration of your experimental lunar cycle with times in days. It can also predict the phase of an unknown specimen from calibrated marker peaks or from the relative expression of markers in timed references.

## Install and try it

From a local checkout, run `R CMD build PhaseBrew` in the parent directory, then `R CMD INSTALL PhaseBrew_0.7.0.tar.gz`. The built archive includes the rendered vignettes. To install the default branch from GitHub, use `remotes::install_github("IsaacTheGrey/PhaseBrew", build_vignettes = TRUE)` with knitr, rmarkdown, and Pandoc available. Supply a branch or commit in `ref` to install a specific revision. For a code-only installation, run `R CMD INSTALL .` inside the package directory. Install the Bioconductor packages edgeR and limma before building to run the count-model and simulator examples. Base R handles dense matrices. Install Matrix to work with sparse single-cell counts.

Open the tutorials from R with `vignette(package = "PhaseBrew")`, or open a topic directly.

| Workflow | R command |
| --- | --- |
| Test a daily rhythm in bulk RNA-seq and plot a gene across two cycles | `vignette("bulk-rhythms", package = "PhaseBrew")` |
| Aggregate cells by specimen, handle an absent cell type, and test cell-type rhythms | `vignette("single-cell-pseudobulk", package = "PhaseBrew")` |
| Predict unknown specimen phases and evaluate circular prediction intervals | `vignette("marker-phase", package = "PhaseBrew")` |
| Compare equal-budget designs for daily and lunar clocks before collecting samples | `vignette("sampling-design", package = "PhaseBrew")` |

```r
library(PhaseBrew)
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

For bulk counts, give each biological specimen its own column. Use the full count matrix to estimate library sizes before filtering genes for the ensemble. By default, `normalize_counts()` computes log2(CPM + 0.5) from library totals. With edgeR installed, `method = "TMM"` adjusts effective library sizes for differences in composition.

```r
# counts: genes x specimens. samples: one row per biological specimen.
stopifnot(!anyDuplicated(samples$sample_id),
          all(colnames(counts) %in% samples$sample_id))
meta <- samples[match(colnames(counts), samples$sample_id), , drop = FALSE]
norm <- normalize_counts(counts, method = "TMM", return_details = TRUE)
head(norm$samples[, c("sample", "norm_factor", "top_gene", "top_fraction")])
bulk <- detect_rhythms(norm$expression, meta$time, period = 24)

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

## Check the design and fit more than one period

Keep all times and periods in one unit. For a lunar entrainment experiment, use the duration of the actual experimental cycle. Here both periods are specified in hours.

```r
periods <- c(daily = 24, lunar = 29.53 * 24)
design <- check_design(meta, periods = periods, covariates = "batch")
design$coverage
design$alias
plot(design)
```

The coverage table reports the largest unsampled arc per cycle, the number of cycles spanned, and whether each sine/cosine pair adds two estimable coefficients after accounting for batch and the other periods. Near-alias warnings summarize overlap among the sampled waves. If daily and lunar phase track each other on the observed dates, their separate effects can have large uncertainty even with many replicates.

If a later collection revisits an earlier phase, check how closely the observed expression agrees. Pass elapsed times so that, for example, hours 2 and 26 remain distinguishable. Use the same normalized expression and gene filter as in your rhythm analysis.

```r
agreement <- check_repeated_phase(norm$expression, meta$time, period = 24,
                                  group = meta$genotype, threshold = 1,
                                  min_replicates = 2)
agreement$summary
```

Each summary row compares two collections one period apart within a genotype. For log2 expression, `fraction_at_threshold` is the fraction of eligible genes whose mean changed by at least one log2 unit when `threshold = 1`. The per-gene means, observation counts and signed changes are in `agreement$features`. With only one collection at each phase, both tables are empty.

For raw bulk or cell-type pseudobulk counts, install limma and edgeR with Bioconductor. The count model uses TMM library normalization, voom precision weights and empirical Bayes variance moderation. Its gene-by-period table tests each period conditional on the other periods and covariates. It compares full and reduced models using the same gene-specific weights and, when supplied, within-donor correlation. BH adjustment covers the tested gene–period pairs in that call.

If your quantifier apportions reads across features (for example, featureCounts with `--fraction`), pass the original fractional counts with `allow_fractional = TRUE` to `detect_rhythms_voom()`, `compare_rhythms()`, or `fit_rhythm_profiles(method = "voom")`. These functions estimate their own effective library sizes and precision weights. For log-CPM or other normalized expression supplied directly, use `detect_rhythms()`.

```r
joint <- detect_rhythms_voom(counts, meta$time, periods = periods,
                             covariates = meta["batch"])
# Compare the count and ensemble results at a single, prespecified period.
voom24 <- detect_rhythms_voom(counts, meta$time, periods = 24)
effects <- merge(bulk, voom24[, c("gene", "p_voom", "q_voom")], by = "gene")
```

The default count filter can change the tested family relative to the ensemble. For repeated specimens from the same donor, pass `donor` to the count model to estimate a common within-donor correlation. Sparse cell data should first be aggregated by specimen and cell type using `pseudobulk_counts()`.

## Inspect one gene and its replicates

Fit the same periods and covariates used for detection. A profile can then be plotted for any retained gene without rerunning voom. The first view shows the combined fit over elapsed time. The second folds observations onto the selected period after adjusting for the other fitted clocks. In both panels, fitted nuisance effects are centered at their specimen mean.

```r
# Try this with expr and time from the first example.
profiles <- fit_rhythm_profiles(expr, time, periods = 24)
early <- gene_profile(profiles, "early", period = 24)
plot(early, time_unit = "hours")
early$samples
early$components

# With raw bulk or cell-type pseudobulk counts:
profiles <- fit_rhythm_profiles(counts, meta$time, periods = periods,
                               method = "voom", covariates = meta["batch"])
plot(gene_profile(profiles, "your_gene_id", period = 24), time_unit = "hours")
```

Points represent individual biological specimens. Specimens sharing a time are spread slightly on the horizontal axis for visibility. A rug mark indicates missing expression. The returned tables retain exact times, observed and fitted expression, residuals, and the values shown in each panel. The plotted curve represents the fitted fundamental at each specified clock. The [mouse liver example](inst/examples/plot-bmal1.R) uses the public GSE108688 count matrix and plots all 18 normal-chow specimens.

To use the same fitted curves in **platycycle**, call `export_platycycle(profiles, genes, "clock-panel", view = "phase", period = 24, time_unit = "hours")`, with `genes` a character vector of retained IDs. The new directory contains two CSVs and a dataset configuration. Use it as the viewer's data directory and add the object in `config.json` to its `DATASET_CONFIG` list. The configured groups label the fitted curve and the specimens separately.

## Compare sampling schedules before collection

Each entry in a schedule is one independent specimen. Duplicate times allocate extra biological replicates. Record elapsed time through the whole experiment in common units across all clocks.

```r
at_times <- function(days) as.vector(outer(24 * days, c(0, 6, 12, 18), "+"))
schedules <- list(
  more_days = at_times(seq(0, 55, by = 5)),
  more_replicates = rep(at_times(seq(0, 55, by = 11)), each = 2)
)
plan <- simulate_design(schedules, periods = c(daily = 24, lunar = 29.53 * 24),
                        n_sim = 100, amplitude = c(0.55, 0.7), dispersion = 0.2,
                        dropout = 0.1, seed = 197)
plan$summary
plan$by_period
plot(plan, metric = "power")
```

Choose amplitudes, baseline counts, dispersion, and frequency of rhythmic genes that reflect your proposed experiment. The simulator draws negative-binomial counts with known phases, drops planned specimens at the specified probabilities and fits each retained schedule using the joint count model. Compare power, false discoveries, wrong-clock calls, and circular phase error. The output includes fit success and Monte Carlo standard errors. Failed fits count as zero discoveries in the power calculation. Phase error is conditional on obtaining an estimate. A schedule table with a `dropout` column can model different loss probabilities for different specimens. [Equal-budget example and assumptions](inst/examples/design-planning/README.md)

## Compare rhythmic responses between conditions

```r
change <- compare_rhythms(counts, time = meta$time, group = meta$genotype,
                          reference = "wild_type", period = 24,
                          covariates = meta["batch"])
change[order(change$q_diff), c("gene", "q_diff", "amplitude_diff",
                               "phase_shift", "phase_shift_halfwidth", "status")]
```

The joint interaction test asks whether the sinusoidal response differs between two groups after allowing their mean expression to differ. The amplitude difference and signed phase shift run from reference to comparison group. A positive shift is a later peak, measured along the shortest circular arc. A phase interval covering the cycle indicates that the data do not resolve the shift.

## What the detector reports

- A partial F test for the fundamental sine/cosine pair, plus its amplitude and peak time relative to time zero.
- A permutation test on expression ranks using up to two harmonic pairs. This can capture sharper peaks and two peaks per supplied cycle.
- A natural log Bayes factor from Gaussian models with one or two harmonic pairs. Positive values favor a rhythmic alternative under the specified prior.
- A combined p-value calibrated by recomputing all three scores on shared permutations, with a BH-adjusted value in `q_omnibus`. The methods share the same observations and harmonic basis. Their agreement provides correlated evidence.

Supply biological replicates at their actual timestamps. Conditional permutation tests require exchangeable specimens within each block and nuisance profile. The `blocks` argument restricts shuffling. A repeat sample from the same animal can retain serial dependence even after adjusting for the animal. See `?detect_rhythms` for covariate, missing-value and status handling. The default 999 permutations gives a minimum p-value of 0.001. For genome-wide testing plan sufficient permutations for the intended BH threshold and number of discoveries. The reported phase describes the fundamental and can be poorly determined for two-peaked rhythms.

Before a large screen, run `permutation_resolution(n_tests = 20000, permutations = 999, target_rank = 200)`. At BH 0.05, the first rank that could pass with this budget is 400. At rank 200, a budget of at least 1,999 permutations is needed just to reach the threshold. More draws can be needed to estimate tail probabilities precisely.

At the start of a permutation run, `detect_rhythms()` reports the p-value floor and the earliest possible BH crossing if all input genes yield an omnibus p-value. If fewer genes are testable, the final message gives the actual family size. Genes that share a missing-data pattern can reuse calculations. The timing benchmark measures how long the same number of missing observations takes when spread across different patterns. [Missing-data timings](inst/benchmarks/missingness/README.md)

## Predict an unknown specimen's phase

The default method uses known marker peaks and a reference level and scale for each marker. Marker peaks and training times must use the same units and phase origin. Use independent, timed expression from the same tissue or cell type on a comparable scale. Alternatively, supply calibrated named `baseline` and `amplitude` vectors. For data already expressed in baseline-subtracted, amplitude-scaled units, supply zeros and ones respectively.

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

To learn the clock from **relative expression within each specimen**, supply marker IDs and a timed reference. Each reference and target column is centered and scaled across its usable markers. A common shift or positive multiplier on the supplied expression scale leaves the prediction unchanged. A gene-specific change in measurement or biology can still move the estimate. Use log-normalized expression and validate transfer on held-out specimens from the intended tissue and assay.

```r
infer_phase(target, names(peaks), reference_expression = reference,
            reference_time = reference_time, method = "within_specimen")
```

One target column is sufficient. The reference supplies the clock's time origin. For cell-type pseudobulks, use each specimen's cell-type profile as a column and train on an appropriate reference.

## Put an interval around a phase prediction

```r
prediction <- infer_phase_interval(target_expr, peaks,
    calibration_expression = calibration_expr, calibration_time = calibration_times,
    reference_expression = training_expr, reference_time = training_times,
    coverage = 0.90)
```

Use three distinct sets of biological specimens. Choose markers and fit their profiles using the training set, calibrate errors on independent labeled specimens, and make predictions on the target set. All sets need comparable normalization, marker phase origin and units. A calibrated interval can cross phase zero. Wide and full-circle intervals identify estimates with little timing information. Nominal split-conformal coverage applies marginally to exchangeable calibration and target specimens. Coverage can change across tissues, diets or experimental batches.

## Evidence

### Collection-time prediction against tauFisher

We compared PhaseBrew 0.7.0 with tauFisher 1.0.0 on anonymous mouse expression profiles. Both PhaseBrew modes used the same markers, selected from the timed bulk reference. Each method predicted the same targets without target-time calibration. Values are median absolute errors on a 24-hour circle.

| Target | Profiles | PhaseBrew calibrated | PhaseBrew within specimen | tauFisher |
|---|---:|---:|---:|---:|
| Liver RNA-seq, normal chow, one replicate per time held out per fold | 18 | 1.24 h | 0.67 h | 1.00 h |
| Liver RNA-seq, train on normal chow and predict high fat | 18 | 1.69 h | 1.75 h | 1.00 h |
| Independent liver microarray, normal chow | 18 | 5.34 h | 1.21 h | 2.00 h |
| Independent liver microarray, high fat | 18 | 5.70 h | 3.39 h | 3.50 h |
| Independent SCN single-cell data pooled by collection time | 12 | 5.07 h | 4.89 h | 1.50 h |

The liver transfer results motivated the within-specimen method, so this is a retrospective evaluation. The calibrated mode placed all 36 liver arrays between ZT3.4 and ZT5.6 despite the six collection times spanning the day. The within-specimen mode recovered 11 of 18 normal-chow collection times within two hours. On the SCN targets, using tauFisher's marker panel reduced the within-specimen median error to 1.98 h. Each SCN prediction is for a whole-tissue pool, and its label is collection time. Individual-cell phase accuracy remains untested. [Liver methods and predictions](inst/benchmarks/taufisher/README.md) · [SCN methods and predictions](inst/benchmarks/taufisher-scn/README.md) · [Paired errors for every target](inst/benchmarks/taufisher/results/paired-errors.png)

### Other validation studies

In three 20,000-gene simulations with 200 planted rhythms each, the original ensemble at 999 permutations made zero discoveries at BH 0.05. Voom recovered 68.7% with its default expression filter and 83.0% with all nonzero genes included. Filtering accounted for a substantial difference in sensitivity among low-count genes. The permutation budget and input filtering policy are part of the analysis specification.

In a retrospective mouse liver RNA-seq test, median collection-time error was 1.18 hours in six held-out normal-chow specimens and 1.80 hours in 18 high-fat-fed specimens. A nearest-reference predictor achieved 2.00 and 0.00 hours, respectively, on the same clock-time grid.

With one collection time held out at a time in a separate microarray study, an RNA-seq marker panel gave median errors of 2.11 hours for normal chow and 3.59 hours for high fat after recalibration on other arrays from the same diet. Learning the markers on the training arrays gave 0.74 and 0.73 hours, respectively. The same-panel nearest-reference comparator had a four-hour minimum error on this grid. [Results by cohort and collection time](inst/benchmarks/liver-transfer/README.md)

In a separate evaluation that included both diets, nominal 90% intervals contained the collection time for 33 of 36 arrays and spanned a median of 11.81 hours. At 95%, all intervals covered the full day with only 12 specimens available to calibrate each fold. [Interval coverage and width](inst/benchmarks/liver-transfer/intervals.md)

- [Literature review and model assumptions](inst/review.md)
- [Original bulk and single-cell simulation and external method comparison](inst/benchmarks/README.md)
- [Genome-scale sparse-signal and all-null benchmarks](inst/benchmarks/genome-scale/README.md)
- [Joint daily and lunar models under crossed and confounded sampling](inst/benchmarks/joint-clocks/README.md)
- [Phase intervals under marker errors, dropout and batch shifts](inst/benchmarks/phase-validation/README.md)
- [Blinded phase prediction in a biological time course](inst/benchmarks/biological/README.md)

The benchmark directories contain reproduction scripts and measured results. Locate them after installation with `system.file("benchmarks", package = "PhaseBrew")`.

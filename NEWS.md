# PhaseBrew 0.7.1

* New S3 objects use the `phasebrew_` class names. Saved objects from versions 0.6.0 and 0.7.0 already carry these classes. For an object saved with 0.5.0 or earlier, assign its current class after loading, for example `class(fit) <- "phasebrew_profile_fit"` for a fitted profile model. The corresponding classes for designs, extracted gene profiles and simulations are `phasebrew_design`, `phasebrew_gene_profile` and `phasebrew_simulation`.
* New platycycle exports use `phasebrew_elapsed` or `phasebrew_phase` as their dataset identifier. Use the `kind` in the exported `config.json` when referring to a dataset.

* `compare_rhythms()` accepts several genotypes and a named reference. Each mutant–reference fit retains its own filters and weights. One Benjamini–Hochberg adjustment covers the finite interaction p-values across the requested contrasts.
* Corrected spurious voom rhythm calls and peak annotations for numerically flat genes on narrow sampling windows. Genotype fits report a missing peak and phase shift when a group has numerically zero rhythmic amplitude. Rerun earlier count analyses that used a narrow phase window.
* `check_design()` checks each planned genotype contrast for phase coverage, confounded covariates and residual replication. A runnable example estimates power for a specified mutant phase shift under equal-budget schedules.
* `infer_cell_phase()` scores raw single-cell counts against a timed marker reference and retains low-coverage barcodes with missing phase. The generic phase functions also accept numeric sparse Matrix assays. The single-cell tutorial evaluates collection-time predictions on held-out animals.
* The quick start follows a single raw-count workflow. New benchmarks compare the package with RAIN, JTK_CYCLE and dryR on simulated expression and measure marker detection in individual mouse SCN cells. External comparator packages are optional benchmark dependencies.

# PhaseBrew 0.7.0

* `infer_phase()` and `infer_phase_interval()` accept `method = "within_specimen"`. Supply a marker panel and independent timed reference profiles. The method learns how relative expression across the panel changes through the cycle and can score a single target specimen. The default method is `"calibrated"`.

# PhaseBrew 0.6.0

* The package adopted the name PhaseBrew. Install `IsaacTheGrey/PhaseBrew` and use `library(PhaseBrew)`. This release introduced PhaseBrew class names and supported saved objects from versions through 0.5.0.
* New benchmarks compare collection-time predictions against tauFisher on held-out mouse liver RNA-seq, independent liver microarrays and pooled single-cell SCN profiles. They include reproducible scripts, marker panels, per-profile predictions and circular errors.

# Version 0.5.0

* `check_repeated_phase()` compares observed expression at collection times one period apart within each group. It reports per-gene changes, replicate counts, and the fraction of comparable genes whose absolute change reaches a specified threshold.

# Version 0.4.0

* `normalize_counts()` gains `method = "TMM"` for composition-adjusted log-CPM using edgeR. The default still uses total library size. With either method, `return_details = TRUE` returns the expression matrix and a per-library table with normalization factors, effective library sizes, and the most abundant feature and its share of assigned counts.
* `detect_rhythms_voom()`, `compare_rhythms()`, and voom fits in `fit_rhythm_profiles()` accept raw fractional read assignments with `allow_fractional = TRUE`. The models use fractional values directly. Whole-number validation remains the default.

# Version 0.3.5

* `detect_rhythms()` reports the omnibus p-value floor and earliest possible BH crossing at 0.05 before drawing permutations. If fewer genes yield a p-value than planned, it reports the tested family size after fitting.
* A missing-data benchmark measures runtime at fixed matrix sizes and fixed numbers of missing observations per gene as the number of distinct patterns increases.
* Mouse liver benchmarks compare held-out collection-time predictions in two studies, including RNA-seq to microarray transfer. They report same-panel nearest-reference errors by diet and collection time, and evaluate circular interval coverage and width on separate reference, calibration and target specimens.

# Version 0.3.4

* Pseudobulk aggregation requires one unambiguous specimen, time and optional cell-type value per cell. Composite column names now escape `%` and `|` within labels so that reordering cells or analyzing a subset preserves group identity. To join results across versions, use the original `sample_id` and `cell_type` fields in the specimen table.
* Count models now accept batch factors with unused levels after subsetting specimens. The permutation planner handles inclusive Benjamini–Hochberg cutoffs at numerical boundaries. Design plots accept overrides such as `main`, `xlab` and `ylim`.
* The seed documentation describes R's Box–Muller normal-generator cache. GitHub Actions checks the package on Linux, macOS and Windows and verifies installation of each pushed revision with its vignettes.

# Version 0.3.3

* `compare_rhythms()` assigns F = 0 and p = 1 when the estimated difference between group rhythms is zero to numerical precision. Earlier versions could report significant differences for identical profiles when the residual variance was also near zero.
* Rhythm tests and gene profiles check whether the sampled phases support both harmonic coefficients. This corrects spurious amplitude and phase estimates on schedules such as two opposite phases repeated over a 29.53-day cycle. The ensemble reports `no_exchangeable_times` when every permitted permutation stays within a single phase.
* Numeric nuisance covariates are centered and scaled for fitting. The ensemble uses the supplied nuisance values and blocks to restrict permutations. Rerun analyses involving large-offset covariates, underidentified schedules, or nearly identical group profiles to obtain corrected results.

# Version 0.3.2

* Four executable vignettes walk through bulk RNA-seq rhythm detection and gene plots, cell-type pseudobulk analysis, marker-based phase prediction, and sampling-design simulation.

# Version 0.3.1

* `detect_rhythms_voom()` now uses each gene's precision weights for the full and reduced models in its two-coefficient test, including fits with repeated donors. The earlier calculation used a common coefficient correlation. Recompute voom p-values, BH adjustments, and rankings when upgrading. The fitted coefficients and expression profiles use the same model as in 0.3.0. Numerically flat fitted rhythms now receive F = 0 and p = 1.
* The ensemble obtains permutation tail ranks by partial selection and preserves conservative treatment of ties. Rank statistics use the original observed expression ordering. Power-of-two scaling protects squared norms for very large and very small expression units.
* The sampling simulator gives equivalent plans the same seeded results when their specimen rows are reordered. The comparison plot adapts to narrow devices.
* Gene profiles return a missing fitted value for an unobserved specimen whose nuisance effect cannot be estimated. Harmonic peaks remain available when a change of expression units makes an otherwise well-resolved amplitude very small. The platycycle export preserves identifiers that the viewer would otherwise parse as numbers or missing data.

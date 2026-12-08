# PhaseBrew <img src="man/figures/logo.png" align="right" width="128" alt="PhaseBrew logo, a coffee cup with a rhythmic wave rising above it" />

PhaseBrew is an R package for testing expression rhythms at a prespecified period, comparing genotypes, planning collections and estimating phase from timed marker profiles. For a *Platynereis* RNA-seq experiment, start with the raw gene counts, one column per biological specimen or independently collected pool, and the elapsed collection times. Use 24 for a daily cycle measured in hours. For a lunar experiment, use the duration of the actual entrainment cycle in the same units as collection time.

## Install

```r
# Install these once for count models and experimental design simulations.
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma"))
# Install a local 0.7.1 source archive.
install.packages("PhaseBrew_0.7.1.tar.gz", repos = NULL, type = "source")
library(PhaseBrew)
```

The development branch is available with `remotes::install_github("IsaacTheGrey/PhaseBrew", build_vignettes = TRUE)`. Building the tutorials requires knitr, rmarkdown and Pandoc.

## A daily RNA-seq experiment with several genotypes

Suppose `counts` contains gene-by-library counts and `samples` has columns `sample_id`, `time` and `genotype`. Keep independent libraries collected at the same time as separate columns. Record elapsed time so a collection at hour 26 stays distinguishable from hour 2. Use the same time origin for every genotype.

```r
stopifnot(!is.null(colnames(counts)), !anyNA(samples$sample_id),
          !anyDuplicated(colnames(counts)), !anyDuplicated(samples$sample_id),
          setequal(colnames(counts), samples$sample_id))
meta <- samples[match(colnames(counts), samples$sample_id), , drop = FALSE]
reference <- "WT"  # change to the control label in your sample sheet

# Can each planned mutant–control comparison be estimated?
check_design(meta, periods = 24, group = meta$genotype, reference = reference)$comparison

# Which genes have a 24-hour rhythm in the reference genotype?
wt <- meta$genotype == reference
rhythm <- detect_rhythms_voom(counts[, wt, drop = FALSE], meta$time[wt], periods = 24)
head(rhythm[order(rhythm$q_voom, rhythm$p_voom), c("gene", "phase", "amplitude", "q_voom")])

# Which fitted rhythms differ between each mutant and the reference?
change <- compare_rhythms(counts, meta$time, meta$genotype, period = 24, reference = reference)
head(change[order(change$q_diff, change$p_diff),
            c("gene", "comparison", "q_diff", "amplitude_diff", "phase_shift", "status")])
```

Both fits estimate TMM normalization factors and voom precision weights from the supplied counts. For fractional read assignments, pass `allow_fractional = TRUE` to both calls. To account for a measured batch, pass `covariates = meta["batch"]`, subset to the same specimens as the counts. The design check accepts the same covariates. Use `donor` in count models when several collections genuinely come from the same animal.

`q_voom` tests the selected period within the genotype. `q_diff` tests a change in the sine and cosine coefficients together, allowing each genotype its own mean. Each mutant–reference pair has its own fit. One BH adjustment covers all tested gene–contrast pairs in the call. A positive `phase_shift` means a later peak in the mutant. Check `phase_shift_halfwidth` and `status` before interpreting a shift, especially if a genotype has very little rhythmic amplitude. For gene plots use `fit_rhythm_profiles()` and `gene_profile()`. Use `check_repeated_phase()` to inspect agreement between observed collections a cycle apart.

### Where the lab's existing methods fit

| Question | PhaseBrew workflow | Related lab method |
| --- | --- | --- |
| Does expression cycle within one genotype? | `detect_rhythms_voom()` tests the fundamental wave at each supplied period. `detect_rhythms()` offers a permutation-based test on normalized expression and can pick up a second harmonic. | RAIN is useful for asymmetric rhythms. JTK_CYCLE compares ranks with rhythmic templates. [RAIN](https://doi.org/10.1177/0748730414553029) · [JTK_CYCLE](https://doi.org/10.1177/0748730410379711) |
| Has the rhythm changed in a mutant? | `compare_rhythms()` tests the genotype interaction directly and estimates amplitude and phase differences. Differences between within-genotype hit lists cannot establish this interaction. | dryR selects among shared, group-specific and changed rhythms by model weight. A dryR BIC weight and a PhaseBrew adjusted p-value answer different questions. [dryR](https://doi.org/10.1073/pnas.2015803118) |

For genome-wide screens using the permutation detector, `permutation_resolution()` shows whether the requested budget can reach the intended BH threshold. At 999 permutations the smallest possible raw p-value is 0.001. The package includes a [controlled comparison with the lab methods](inst/benchmarks/lab-methods/README.md) and a [20,000-gene benchmark](inst/benchmarks/genome-scale/README.md).

## Design the collection

Use `check_design()` on each candidate sample sheet before collecting animals. Spread each genotype across the cycle, balance batches or chambers where possible, and record environmental disturbances. More specimens at one phase cannot fill a gap elsewhere in the cycle. For joint daily and lunar models, check the largest gaps and the alias table using elapsed time across both cycles.

Use `simulate_design()` to compare equal-budget schedules for detecting rhythms. Set the abundance, dispersion, amplitude and expected specimen loss from comparable pilot libraries. The [sampling tutorial](vignettes/sampling-design.Rmd) covers within-genotype detection power and planning a genotype comparison. There is no single best schedule without an endpoint, a specimen budget and plausible effect sizes.

## Work with single cells

| Biological question | Unit of analysis | Workflow |
| --- | --- | --- |
| Which genes cycle in a cell type? | One count profile per independent specimen and cell type | Sum raw counts with `pseudobulk_counts()`, then use the bulk count workflow within each cell type. An absent cell type contributes no column. [Pseudobulk tutorial](vignettes/single-cell-pseudobulk.Rmd) |
| What phase does the marker panel predict for this cell? | One cell barcode | Supply raw UMI counts and a matching timed marker reference to `infer_cell_phase()`. The result includes a marker detection count and a row for every barcode. [Single-cell workflow](vignettes/single-cell-pseudobulk.Rmd) |

For `infer_cell_phase()`, supply full-library raw counts for each target cell. Prepare the timed reference on the natural-log `log1p(counts per 10,000)` scale, for example by averaging normalized cells of the same type within each training animal. The default screen requires three detected markers. Validate that threshold and the marker panel on held-out animals from the intended tissue and assay, reporting both circular error and the fraction of cells scored. Collection time is an external label. Individual oscillator phase can differ among cells from the same animal, and accuracy in individual worm cells remains unverified. For independent specimens, `infer_phase_interval()` can calibrate circular intervals on a separate timed cohort. [Marker-phase tutorial](vignettes/marker-phase.Rmd) · [Mouse SCN benchmark](inst/benchmarks/taufisher-scn/README.md)

Open the rendered tutorials with `vignette(package = "PhaseBrew")`. Additional examples cover [bulk RNA-seq and plotting](vignettes/bulk-rhythms.Rmd), [daily and lunar models](inst/benchmarks/joint-clocks/README.md), [held-out mouse liver phase prediction](inst/benchmarks/taufisher/README.md) and [model assumptions](inst/review.md). Existing benchmark scripts and results are also available through `system.file("benchmarks", package = "PhaseBrew")`.

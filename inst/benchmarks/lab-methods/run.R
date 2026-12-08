# Run with PhaseBrew, edgeR, limma, rain, MetaCycle, dryR and BiocParallel installed.
# Usage: Rscript --vanilla inst/benchmarks/lab-methods/run.R output-directory
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# dryR references functions from its attached Depends packages.
suppressPackageStartupMessages(library(dryR))
BiocParallel::register(BiocParallel::SerialParam())

time <- rep(rep(seq(0, 20, by = 4), each = 3), 2)
group <- rep(c("wild", "mutant"), each = length(time) / 2)
wild <- group == "wild"
classes <- c(rep("flat", 100), rep(c("shared", "shared_with_mean_shift", "phase_shift",
                                   "loss", "gain", "asymmetric_shared"), each = 20))
genes <- paste0("gene", seq_along(classes))
truth <- data.frame(gene = genes, class = classes, wild_rhythmic = !classes %in% c("flat", "gain"),
                    differential = classes %in% c("phase_shift", "loss", "gain"))

simulate_counts <- function(seed) {
    set.seed(seed)
    n <- length(genes)
    phase <- runif(n, 0, 24)
    amp <- runif(n, 0.45, 1.15)
    baseline <- runif(n, log2(40), log2(1000))
    dispersion <- runif(n, 0.03, 0.15)
    depth <- exp(rnorm(length(time), sd = 0.2))
    out <- vapply(seq_along(time), function(i) {
        relative_phase <- ((time[i] - phase - 6 * (!wild[i] & classes == "phase_shift")) %% 24) / 24
        wave <- cos(2 * pi * relative_phase)
        # A triangular daily waveform spends 2/3 of the cycle falling from the peak.
        asymmetric <- classes == "asymmetric_shared"
        f <- relative_phase[asymmetric]
        wave[asymmetric] <- ifelse(f <= 2/3, 1 - 3*f, -1 + 6*(f - 2/3))
        wave[classes == "flat" | (wild[i] & classes == "gain") |
                 (!wild[i] & classes == "loss")] <- 0
        mu <- depth[i] * 2^(baseline + amp * wave + (!wild[i] & classes == "shared_with_mean_shift"))
        stats::rnbinom(n, size = 1 / dispersion, mu = mu)
    }, numeric(n))
    dimnames(out) <- list(genes, paste0("sample", seq_along(time)))
    out
}

run_cohort <- function(seed) {
    counts <- simulate_counts(seed)
    wt_counts <- counts[, wild, drop = FALSE]
    wt_time <- time[wild]
    log_cpm <- PhaseBrew::normalize_counts(wt_counts, method = "TMM")
    voom <- PhaseBrew::detect_rhythms_voom(wt_counts, wt_time, periods = 24, filter_low = FALSE)
    ensemble <- PhaseBrew::detect_rhythms(log_cpm, wt_time, period = 24, permutations = 999)
    rain <- rain::rain(t(log_cpm), deltat = 4, period = 24, nr.series = 3,
                       method = "independent")
    jtk <- MetaCycle::meta2d("assay.txt", inDF = data.frame(gene = genes, log_cpm),
                             timepoints = wt_time, filestyle = "txt", cycMethod = "JTK",
                             minper = 24, maxper = 24, outputFile = FALSE,
                             releaseNote = FALSE)$JTK
    contrast <- PhaseBrew::compare_rhythms(counts, time, group, period = 24,
                                           reference = "wild", filter_low = FALSE)
    dry <- dryR::dryseq(counts, group, time, period = 24, n.cores = 1)$parameters
    # For two groups dryR models 2 and 3 have a rhythm in one group, model 5
    # has different rhythms, model 4 has a shared rhythm, model 1 has none.
    stopifnot(identical(voom$gene, genes), identical(ensemble$gene, genes),
              identical(rownames(rain), genes), identical(as.character(jtk$CycID), genes),
              identical(contrast$gene, genes), identical(rownames(dry), genes))
    data.frame(seed = seed, truth, voom_q = voom$q_voom, ensemble_q = ensemble$q_omnibus,
               rain_q = p.adjust(rain$pVal, "BH"), jtk_q = jtk$BH.Q, interaction_q = contrast$q_diff,
               dry_model = dry$chosen_model, dry_weight = dry$chosen_model_BICW)
}

scores <- do.call(rbind, lapply(711:713, run_cohort))
write.csv(scores, file.path(out, "gene-scores.csv"), row.names = FALSE)
metrics <- function(family, method, positive, called) {
    stopifnot(!anyNA(called))
    data.frame(family = family, method = method, positives = sum(positive),
               true_calls = sum(positive & called), false_calls = sum(!positive & called),
               sensitivity = mean(called[positive]),
               false_discovery_proportion = if (any(called)) mean(!positive[called]) else 0)
}
results <- rbind(do.call(rbind, lapply(c("voom_q", "ensemble_q", "rain_q", "jtk_q"), function(name)
    metrics("wild rhythm", name, scores$wild_rhythmic, scores[[name]] <= 0.05))),
    metrics("gene by genotype", "interaction_q", scores$differential, scores$interaction_q <= 0.05),
    metrics("gene by genotype", "dryR differential model weight >= 0.9", scores$differential,
            scores$dry_model %in% c(2L, 3L, 5L) & scores$dry_weight >= 0.9))
write.csv(results, file.path(out, "summary.csv"), row.names = FALSE)
print(results, row.names = FALSE)
versions <- c("PhaseBrew", "edgeR", "limma", "rain", "MetaCycle", "dryR", "BiocParallel", "DESeq2")
writeLines(c(R.version.string, paste(versions, vapply(versions, function(pkg)
    as.character(utils::packageVersion(pkg)), character(1L)))), file.path(out, "versions.txt"))

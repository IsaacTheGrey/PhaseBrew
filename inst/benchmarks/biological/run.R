# Run from the PhaseBrew package root, or use an installed PhaseBrew package.
args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args)) args[1] else "biological-output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
if (all(file.exists(file.path("R", c("detect.R", "input.R", "phase.R", "voom.R"))))) {
    for (name in c("detect.R", "input.R", "phase.R", "voom.R")) source(file.path("R", name))
} else {
    library(PhaseBrew)
}
if (!requireNamespace("compareRhythms", quietly = TRUE))
    stop("Install compareRhythms to access the public GSE108688 count matrix.")

# Use a fixed training-only recipe. Four markers per four-hour peak-phase bin
# prevent a cluster of strong markers at one phase from dominating the panel.
train_panel <- function(counts, hours) {
    expr <- normalize_counts(counts)
    expressed <- rowSums(expr >= log2(1 + 0.5)) >= ceiling(ncol(expr) / 2)
    fit <- detect_rhythms(expr[expressed, , drop = FALSE], hours,
                          period = 24, permutations = 0)
    fit <- fit[fit$status == "ok" & is.finite(fit$phase), ]
    ranked <- fit[order(fit$p_harmonic, fit$gene), ]
    by_bin <- split(ranked, floor(ranked$phase / 4))
    if (length(by_bin) != 6L || any(vapply(by_bin, nrow, integer(1)) < 4L))
        stop("The training data did not support the planned panel.")
    panel <- do.call(rbind, lapply(by_bin, head, n = 4L))
    list(panel = panel[, c("gene", "phase", "p_harmonic")],
         peaks = setNames(panel$phase, panel$gene),
         expr = expr[panel$gene, , drop = FALSE], hours = hours)
}

predict_blind <- function(model, unlabeled_counts) {
    # Each specimen uses only its own library total for normalization.
    target <- normalize_counts(unlabeled_counts)[names(model$peaks), , drop = FALSE]
    prediction <- infer_phase(target, model$peaks, reference_expression = model$expr,
                              reference_time = model$hours)
    stopifnot(identical(prediction$sample, colnames(target)), all(prediction$status == "ok"))
    # Nearest timed training specimen after gene-wise standardization learned
    # on training specimens alone. Both predictors receive the identical panel.
    scale <- apply(model$expr, 1, stats::sd)
    nearest <- vapply(seq_len(ncol(target)), function(j) {
        distance <- colSums(((model$expr - target[, j]) / scale)^2)
        model$hours[which.min(distance)]
    }, numeric(1))
    data.frame(id = prediction$sample, calibrated = prediction$phase, nearest = nearest)
}

# Every input for model selection and prediction is explicit. The scoring key
# is used only after predict_blind returns a result for every anonymous sample.
evaluate <- function(counts, metadata, train, test, experiment, seed) {
    stopifnot(!any(train & test))
    model <- train_panel(counts[, train, drop = FALSE], metadata$hour[train])
    set.seed(seed)
    shuffled <- sample(which(test))
    blind <- counts[, shuffled, drop = FALSE]
    colnames(blind) <- sprintf("blind%02d", seq_len(ncol(blind)))
    pred <- predict_blind(model, blind)
    panel <- data.frame(experiment, model$panel, row.names = NULL)
    key <- metadata[shuffled, ]
    errors <- do.call(rbind, lapply(c("calibrated", "nearest"), function(method) {
        estimate <- pred[[method]]
        error <- abs((estimate - key$hour + 12) %% 24 - 12)
        data.frame(experiment, cohort = key$cohort, sample = key$sample,
                   collection_hour = key$hour, method, estimate, error)
    }))
    list(panel = panel, errors = errors)
}

data("high_fat_diet_rnaseq", package = "compareRhythms", envir = environment())
counts <- high_fat_diet_rnaseq
ids <- colnames(counts)
stopifnot(all(grepl("^(NC|HFD)_ZT(0|4|8|12|16|20)_[123]$", ids)),
          !anyDuplicated(ids), !anyDuplicated(rownames(counts)))
fields <- do.call(rbind, strsplit(ids, "_", fixed = TRUE))
metadata <- data.frame(sample = ids, cohort = fields[, 1],
                       hour = as.numeric(sub("^ZT", "", fields[, 2])),
                       replicate = as.integer(fields[, 3]))
control <- metadata$cohort == "NC"
train <- control & metadata$replicate <= 2
within_grid <- evaluate(counts, metadata, train, !train, "specimen holdout", 931L)
# A second independent analysis with all specimens at two clock times withheld.
# Only control animals enter this test of interpolation to untrained clock times.
withheld_hour <- metadata$hour %in% c(8, 20)
unseen <- evaluate(counts, metadata, control & !withheld_hour,
                   control & withheld_hour, "timepoint holdout", 932L)

errors <- rbind(within_grid$errors, unseen$errors)
split_name <- interaction(errors$experiment, errors$cohort, errors$method, drop = TRUE)
summary <- do.call(rbind, lapply(split(errors, split_name), function(d) {
    data.frame(experiment = d$experiment[1], cohort = d$cohort[1], method = d$method[1],
               n = nrow(d), median_absolute_error_h = median(d$error),
               mean_absolute_error_h = mean(d$error), within_2h = mean(d$error <= 2))
}))
write.csv(rbind(within_grid$panel, unseen$panel), file.path(outdir, "panels.csv"), row.names = FALSE)
write.csv(errors, file.path(outdir, "predictions.csv"), row.names = FALSE)
write.csv(summary, file.path(outdir, "summary.csv"), row.names = FALSE)
# Freeze detector rankings and waveforms before scoring their replication in
# the previously withheld normal-chow livers. Use a common eligible set.
reference <- counts[, train, drop = FALSE]
hours <- metadata$hour[train]
voom <- detect_rhythms_voom(reference, hours)
voom <- voom[voom$status == "ok" & is.finite(voom$phase), ]
fit <- detect_rhythms(normalize_counts(reference)[voom$gene, ], hours,
                      permutations = 999L, seed = 941L)
eligible <- fit$status == "ok" & is.finite(fit$phase)
voom <- voom[eligible, ]
fit <- fit[eligible, ]
stopifnot(identical(voom$gene, fit$gene))
top_profiles <- function(genes, peaks, probabilities, n = 100L) {
    cutoff <- sort(probabilities, partial = n)[n]
    keep <- probabilities <= cutoff
    data.frame(gene = genes[keep], peak = peaks[keep], p = probabilities[keep])
}
panels <- list(voom = top_profiles(voom$gene, voom$phase, voom$p_voom),
               omnibus = top_profiles(fit$gene, fit$phase, fit$p_omnibus),
               harmonic = top_profiles(fit$gene, fit$phase, fit$p_harmonic))
# Match the number selected when permutation ties enlarge the ensemble panel.
matched_n <- nrow(panels$omnibus)
panels$voom_matched <- top_profiles(voom$gene, voom$phase, voom$p_voom, matched_n)
panels$harmonic_matched <- top_profiles(fit$gene, fit$phase, fit$p_harmonic, matched_n)
test_nc <- control & !train
observed <- normalize_counts(counts[, test_nc, drop = FALSE])
hour_test <- metadata$hour[test_nc]
replication <- do.call(rbind, lapply(names(panels), function(method) {
    panel <- panels[[method]]
    predicted <- cos(2 * pi * outer(panel$peak, hour_test, "-") / 24)
    correlations <- vapply(seq_len(nrow(panel)), function(i)
        cor(predicted[i, ], observed[panel$gene[i], ]), numeric(1))
    data.frame(method = method, eligible = nrow(fit), selected = nrow(panel),
               scored = sum(is.finite(correlations)),
               median_correlation = median(correlations, na.rm = TRUE),
               proportion_positive = mean(correlations > 0, na.rm = TRUE))
}))
write.csv(replication, file.path(outdir, "rhythm_replication.csv"), row.names = FALSE)
versions <- vapply(c("compareRhythms", "limma", "edgeR"), function(pkg)
    paste(pkg, packageVersion(pkg)), character(1))
writeLines(c(R.version.string, versions), file.path(outdir, "versions.txt"))
print(replication, digits = 3, row.names = FALSE)
print(summary, digits = 3, row.names = FALSE)

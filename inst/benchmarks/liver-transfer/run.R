args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args)) args[1L] else "liver-transfer-output"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(script), "helpers.R"))
load_liver_functions()
liver <- load_liver_data()
rna <- liver$rna_full
rna$study <- "GSE108688"
common_rna <- liver$rna
common_rna$study <- "GSE108688"
array <- liver$array
array$study <- "GSE52333"

# Held-out sample identifiers and times enter scoring only after prediction.
predict_blind <- function(reference, target) {
    x <- target[names(reference$peaks), , drop = FALSE]
    stopifnot(all(is.finite(x)), all(is.finite(reference$expression)))
    colnames(x) <- paste0("target", seq_len(ncol(x)))
    prediction <- infer_phase(x, reference$peaks, reference_expression = reference$expression,
                              reference_time = reference$time)
    stopifnot(identical(prediction$sample, colnames(x)), all(prediction$status == "ok"),
              all(prediction$n_genes == nrow(x)))
    gene_sd <- apply(reference$expression, 1L, sd)
    stopifnot(all(is.finite(gene_sd) & gene_sd > 0))
    nearest <- vapply(seq_len(ncol(x)), function(j) {
        distances <- colSums(((reference$expression - x[, j]) / gene_sd)^2)
        reference$time[which.min(distances)]
    }, numeric(1L))
    list(calibrated = prediction$phase, nearest = nearest)
}

evaluate <- function(experiment, fold, reference, train, target, test, frozen = NULL) {
    ref_samples <- reference$samples[train, ]
    test_samples <- target$samples[test, ]
    stopifnot(length(unique(ref_samples$diet)) == 1L, length(unique(test_samples$diet)) == 1L)
    if (reference$study == target$study)
        stopifnot(!any(ref_samples$sample %in% test_samples$sample))
    train_expr <- reference$expression[, train, drop = FALSE]
    peaks <- frozen
    if (is.null(peaks))
        peaks <- fit_liver_panel(train_expr, ref_samples$hour, filter_rna = reference$study == "GSE108688")
    ref <- liver_reference(peaks, train_expr, ref_samples$hour)
    estimates <- predict_blind(ref, target$expression[, test, drop = FALSE])
    do.call(rbind, lapply(names(estimates), function(method) {
        estimate <- estimates[[method]]
        data.frame(experiment, fold,
                   panel_study = if (is.null(frozen)) reference$study else "GSE108688",
                   panel_diet = if (is.null(frozen)) ref_samples$diet[1] else "NC",
                   reference_study = reference$study, reference_diet = ref_samples$diet[1],
                   reference_n = nrow(ref_samples), usable_markers = length(ref$peaks),
                   target_study = target$study, target_diet = test_samples$diet,
                   sample = test_samples$sample, hour = test_samples$hour, method,
                   estimate_h = estimate, absolute_error_h = abs((estimate - test_samples$hour + 12) %% 24 - 12))
    }))
}

# Fix the cross-study panel once using normal-chow RNA-seq. Target-platform
# feature identifiers are used for matching before any target expression fit.
controls <- common_rna$samples$diet == "NC"
source_expr <- common_rna$expression[, controls, drop = FALSE]
source_hours <- common_rna$samples$hour[controls]
frozen <- fit_liver_panel(source_expr, source_hours, filter_rna = TRUE)
write.csv(data.frame(gene = names(frozen), RNA_peak_hour = unname(frozen)),
          file.path(outdir, "source-panel.csv"), row.names = FALSE)

folds <- list()
for (diet in c("NC", "HFD")) {
    in_rna <- rna$samples$diet == diet
    in_array <- array$samples$diet == diet
    for (r in 1:3) {
        held <- rna$samples$replicate == r
        folds[[length(folds) + 1L]] <- evaluate("RNA replicate holdout", paste0("rep", r),
            rna, in_rna & !held, rna, in_rna & held)
    }
    folds[[length(folds) + 1L]] <- evaluate("RNA diet transfer", diet, rna, !in_rna, rna, in_rna)
    folds[[length(folds) + 1L]] <- evaluate("RNA panel and RNA reference on array", diet,
        common_rna, controls, array, in_array, frozen)
    for (h in seq(0, 20, by = 4)) {
        label <- paste0("ZT", h)
        held <- rna$samples$hour == h
        folds[[length(folds) + 1L]] <- evaluate("RNA time holdout", label,
            rna, in_rna & !held, rna, in_rna & held)
        held <- array$samples$hour == h
        train <- in_array & !held
        test <- in_array & held
        folds[[length(folds) + 1L]] <- evaluate("RNA panel and array reference", label,
            array, train, array, test, frozen)
        folds[[length(folds) + 1L]] <- evaluate("Array panel and array reference", label,
            array, train, array, test)
    }
}

predictions <- do.call(rbind, folds)
group <- c("experiment", "target_study", "target_diet", "method")
sort_keys <- unname(as.list(predictions[c(group, "hour", "sample")]))
predictions <- predictions[do.call(order, sort_keys), ]
summarize <- function(keys, n_expected) {
    do.call(rbind, lapply(split(predictions, rev(predictions[keys]), drop = TRUE), function(d) {
        stopifnot(nrow(d) == n_expected, !anyDuplicated(d$sample))
        error <- d$absolute_error_h
        data.frame(d[1L, keys, drop = FALSE], n = length(error), median_h = median(error),
                   mean_h = mean(error), max_h = max(error), within_2h_n = sum(error <= 2),
                   min_markers = min(d$usable_markers), max_markers = max(d$usable_markers))
    }))
}
overall <- summarize(group, 18L)
by_hour <- summarize(c(group, "hour"), 3L)
stopifnot(nrow(overall) == 24L, nrow(by_hour) == 144L)
write.csv(predictions, file.path(outdir, "predictions.csv"), row.names = FALSE)
write.csv(overall, file.path(outdir, "summary.csv"), row.names = FALSE)
write.csv(by_hour, file.path(outdir, "by-time.csv"), row.names = FALSE)
package_version <- if (file.exists("R/phase.R") && file.exists("DESCRIPTION"))
    read.dcf("DESCRIPTION")[1, "Version"] else as.character(packageVersion("PhaseBrew"))
writeLines(c(R.version.string, paste("PhaseBrew", package_version),
             paste("compareRhythms", packageVersion("compareRhythms")),
             paste("compareRhythms source SHA", packageDescription("compareRhythms", fields = "RemoteSha")),
             paste("Shared unambiguous genes", nrow(source_expr)),
             paste("RNA genes eligible for frozen panel",
                   sum(rowSums(source_expr >= log2(1.5)) >= ceiling(ncol(source_expr) / 2)))),
           file.path(outdir, "versions.txt"))
print(overall, row.names = FALSE, digits = 3)

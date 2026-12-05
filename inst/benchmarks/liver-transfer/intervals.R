# Rscript --vanilla inst/benchmarks/liver-transfer/intervals.R [output-directory]
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(script), "helpers.R"))
load_liver_functions()
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "liver-transfer-output"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

liver <- load_liver_data()
source_nc <- liver$rna$samples$diet == "NC"
peaks <- fit_liver_panel(liver$rna$expression[, source_nc, drop = FALSE],
                         liver$rna$samples$hour[source_nc], filter_rna = TRUE)
samples <- liver$array$samples
expr <- liver$array$expression[names(peaks), , drop = FALSE]
stopifnot(identical(colnames(expr), samples$sample),
          all(table(samples$diet, samples$hour, samples$replicate) == 1L))

score_fold <- function(test_rep) {
    # Rotate three disjoint sets of 12 arrays, one array per diet and time in each.
    ref_rep <- test_rep %% 3L + 1L
    cal_rep <- ref_rep %% 3L + 1L
    ref <- samples$replicate == ref_rep
    cal <- samples$replicate == cal_rep
    test <- which(samples$replicate == test_rep)
    stopifnot(sum(ref) == 12L, sum(cal) == 12L, length(test) == 12L,
              all(ref + cal + (samples$replicate == test_rep) == 1L))
    model <- liver_reference(peaks, expr[, ref, drop = FALSE], samples$hour[ref])
    target <- expr[, test, drop = FALSE]
    colnames(target) <- paste0("target_", seq_along(test))
    do.call(rbind, lapply(c(0.80, 0.90, 0.95), function(level) {
        fit <- infer_phase_interval(target, model$peaks,
                                    calibration_expression = expr[, cal, drop = FALSE],
                                    calibration_time = samples$hour[cal],
                                    reference_expression = model$expression,
                                    reference_time = model$time, coverage = level)
        stopifnot(identical(fit$sample, colnames(target)), all(fit$status == "ok"),
                  all(fit$n_calibration == sum(cal)), all(fit$n_genes == length(model$peaks)))
        truth <- samples$hour[test]
        error <- abs((fit$phase - truth + 12) %% 24 - 12)
        covered <- fit$full_circle | error <= fit$width / 2
        data.frame(diet = samples$diet[test], specimen = samples$sample[test],
                   hour = truth, nominal = level, reference_replicate = ref_rep,
                   calibration_replicate = cal_rep, target_replicate = test_rep,
                   n_calibration = fit$n_calibration, n_markers = fit$n_genes,
                   predicted_h = fit$phase, error_h = error, lower_h = fit$lower,
                   upper_h = fit$upper, wraps = fit$wraps, width_h = fit$width,
                   full_circle = fit$full_circle, covered = covered)
    }))
}

predictions <- do.call(rbind, lapply(1:3, score_fold))
stopifnot(all(table(predictions$specimen, predictions$nominal) == 1L),
          all(predictions$full_circle[predictions$nominal == 0.95]))
summarize <- function(d, diet = "both", hour = NA_integer_) {
    data.frame(nominal = d$nominal[1L], diet = diet, hour = hour, n = nrow(d),
               n_covered = sum(d$covered), coverage = mean(d$covered),
               median_width_h = median(d$width_h), n_full_circle = sum(d$full_circle))
}
summary_table <- do.call(rbind, lapply(split(predictions, predictions$nominal), function(level) {
    by_diet <- lapply(split(level, level$diet), function(d) {
        by_time <- lapply(split(d, d$hour), function(t) summarize(t, t$diet[1L], t$hour[1L]))
        rbind(summarize(d, d$diet[1L]), do.call(rbind, by_time))
    })
    rbind(summarize(level), do.call(rbind, by_diet))
}))
write.csv(predictions, file.path(out, "intervals-predictions.csv"), row.names = FALSE)
write.csv(summary_table, file.path(out, "intervals-summary.csv"), row.names = FALSE, na = "")
print(subset(summary_table, is.na(hour)), row.names = FALSE, digits = 3)

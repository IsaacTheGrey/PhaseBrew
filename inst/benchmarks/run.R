# From the source package root: Rscript --vanilla inst/benchmarks/run.R output-dir
# Also works in a clean R session with PhaseWeave installed.
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1L]] else "benchmark-output"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
if (all(file.exists(file.path("R", c("input.R", "detect.R", "phase.R"))))) {
    for (f in c("input.R", "detect.R", "phase.R")) source(file.path("R", f))
} else {
    library(PhaseWeave)
}
packages <- c("Matrix", "limma", "edgeR", "MetaCycle")
for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Benchmark requires ", pkg)
}

new_truth <- function(period) {
    classes <- rep(c("sine", "pulse", "null"), times = c(24, 24, 112))
    data.frame(gene = sprintf("g%03d", seq_along(classes)), class = classes,
               peak = runif(length(classes), 0, period),
               amplitude = runif(length(classes), 0.45, 1.3),
               baseline = exp(runif(length(classes), log(20), log(350))),
               dispersion = runif(length(classes), 0.12, 0.32))
}

expected_counts <- function(truth, time, period) {
    angle <- outer(truth$peak, time, "-") * 2 * pi / period
    wave <- cos(angle)
    pulse <- truth$class == "pulse"
    wave[pulse, ] <- 2 * (exp(2 * wave[pulse, ]) - exp(-2)) / (exp(2) - exp(-2)) - 1
    wave[truth$class == "null", ] <- 0
    truth$baseline * 2^(truth$amplitude * wave)
}

bulk_counts <- function(truth, time, period) {
    mu <- expected_counts(truth, time, period)
    mu <- sweep(mu, 2, exp(rnorm(length(time), sd = 0.25)), "*")
    matrix(rnbinom(length(mu), mu = mu, size = 1 / truth$dispersion), nrow(truth),
           dimnames = list(truth$gene, paste0("s", seq_along(time))))
}

cell_counts <- function(truth, time, period) {
    # Shared biological variability for all cells from one specimen.
    sample_mu <- expected_counts(truth, time, period)
    names_list <- paste0("s", seq_along(time))
    cells_A <- sample(14:40, length(time), replace = TRUE)
    cells_A[sample.int(length(time), 2L)] <- 0L
    cells_B <- sample(8:22, length(time), replace = TRUE)
    index <- rep(seq_along(time), cells_A + cells_B)
    types <- unlist(Map(function(a, b) rep(c("A", "B"), times = c(a, b)),
                        cells_A, cells_B), use.names = FALSE)
    donor_effect <- matrix(rnorm(length(sample_mu), sd = 0.32), nrow(truth))
    means_A <- sample_mu * exp(donor_effect)
    means_B <- truth$baseline * exp(donor_effect)
    mu <- means_B[, index, drop = FALSE]
    mu[, types == "A"] <- means_A[, index[types == "A"], drop = FALSE]
    mu <- sweep(mu / 70, 2, exp(rnorm(length(index), sd = 0.45)), "*")
    cell_ids <- paste0("c", seq_along(index))
    counts <- matrix(rnbinom(length(mu), mu = mu, size = 0.8), nrow(truth),
                     dimnames = list(truth$gene, cell_ids))
    metadata <- data.frame(sample_id = names_list[index], time = time[index],
                           type = types, row.names = cell_ids)
    pb <- pseudobulk_counts(Matrix::Matrix(counts, sparse = TRUE), metadata,
                            cell_type_col = "type")
    keep <- pb$samples$cell_type == "A"
    list(counts = as.matrix(pb$counts[, keep, drop = FALSE]), time = pb$samples$time[keep],
         n_cells = sum(keep * pb$samples$n_cells))
}

# Average precision integrates the stepwise PR curve at distinct thresholds,
# treating equal scores as a single block. AUROC gives half credit for ties.
score_method <- function(method, score, p, truth) {
    positive <- truth$class != "null"
    stopifnot(length(score) == nrow(truth), all(is.finite(score)))
    sorted <- order(score, decreasing = TRUE)
    last <- c(diff(score[sorted]) != 0, TRUE)
    tp <- cumsum(positive[sorted])[last]
    precision <- tp / seq_along(sorted)[last]
    n1 <- sum(positive)
    n0 <- sum(!positive)
    auc <- (sum(rank(score)[positive]) - n1 * (n1 + 1) / 2) / (n0 * n1)
    ap <- sum(diff(c(0, tp / n1)) * precision)
    q <- p.adjust(p, "BH")
    calls <- q <= 0.05
    fdp <- if (all(is.na(calls))) NA_real_ else sum(calls & !positive) / max(1, sum(calls))
    data.frame(method, auroc = auc, average_precision = ap, null_p05 = mean(p[!positive] <= 0.05),
               discoveries = sum(calls), sensitivity = mean(calls[positive]),
               sine_sensitivity = mean(calls[truth$class == "sine"]),
               pulse_sensitivity = mean(calls[truth$class == "pulse"]), fdp)
}

compare_methods <- function(counts, time, truth, period, seed) {
    expr <- normalize_counts(counts)
    pw <- detect_rhythms(expr, time, period, permutations = 999, seed = seed)
    stopifnot(identical(pw$gene, truth$gene), all(pw$status == "ok"))
    angle <- 2 * pi * time / period
    design <- cbind(intercept = 1, cosine = cos(angle), sine = sin(angle))
    dge <- edgeR::normLibSizes(edgeR::DGEList(counts))
    v <- limma::voom(dge, design, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(v, design))
    top <- limma::topTable(fit, coef = 2:3, number = Inf, sort.by = "none")
    voom_p <- top[truth$gene, "P.Value"]
    meta <- MetaCycle::meta2d("input.csv", filestyle = "csv", inDF = data.frame(id = truth$gene, expr),
                              timepoints = time, minper = period, maxper = period, cycMethod = "LS",
                              outputFile = FALSE, outIntegration = "noIntegration", releaseNote = FALSE)
    ls_p <- meta$LS$p[match(truth$gene, meta$LS$CycID)]
    pvalues <- list("PhaseWeave omnibus" = pw$p_omnibus, "PhaseWeave harmonic" = pw$p_harmonic,
                    "PhaseWeave rank" = pw$p_rank, "limma-voom" = voom_p, "MetaCycle LS" = ls_p)
    out <- lapply(names(pvalues), function(m) score_method(m, -pvalues[[m]], pvalues[[m]], truth))
    out[[length(out) + 1L]] <- score_method("PhaseWeave log BF", pw$log_bf, rep(NA_real_, nrow(truth)), truth)
    do.call(rbind, out)
}

phase_outcomes <- function(truth, training, time, period) {
    future_time <- (sample.int(24) - runif(24)) / 24 * period
    train <- normalize_counts(training)
    test <- normalize_counts(bulk_counts(truth, future_time, period))
    # Same external signature of known rhythmic genes for both predictors.
    panel <- which(truth$class == "sine")
    peaks <- setNames(truth$peak[panel], truth$gene[panel])
    test <- test[panel, , drop = FALSE]
    train <- train[panel, , drop = FALSE]
    estimate <- infer_phase(test, peaks, period, reference_expression = train, reference_time = time)
    stopifnot(all(estimate$status == "ok"))
    # Nearest timed specimen in Euclidean distance after training-only gene standardization.
    center <- rowMeans(train)
    spread <- apply(train, 1, sd)
    train_z <- (train - center) / spread
    test_z <- (test - center) / spread
    nearest <- apply(test_z, 2, function(x) time[which.min(colSums((train_z - x)^2))] %% period)
    circular_error <- function(pred) abs(((pred - future_time + period / 2) %% period) - period / 2)
    errors <- list("PhaseWeave" = circular_error(estimate$phase),
                   "nearest reference" = circular_error(nearest))
    do.call(rbind, lapply(names(errors), function(name) {
        data.frame(method = name, test_sample = seq_along(future_time),
                   error = unname(errors[[name]]), error_fraction = unname(errors[[name]]) / period)
    }))
}

det <- phases <- designs <- list()
for (i in seq_len(6)) {
    seed <- 9010L + i
    set.seed(seed)
    period <- if (i %% 2L) 24 else 29.5306
    units <- if (i %% 2L) "hours" else "days"
    grid <- (seq(0, 2.5, length.out = 16) + runif(16, -0.032, 0.032)) * period
    grid <- grid - min(grid)
    reps <- sample(c(rep(1, 3), rep(2, 6), rep(3, 7)))
    time <- rep(grid, reps)
    truth <- new_truth(period)
    bulk <- bulk_counts(truth, time, period)
    sc <- cell_counts(truth, time, period)
    designs[[i]] <- data.frame(seed, period, units, time = grid, bulk_replicates = reps,
                               type_A_replicates = vapply(grid, function(t) sum(sc$time == t), integer(1)))
    for (assay in c("bulk", "pseudobulk A")) {
        bulk_assay <- assay == "bulk"
        counts <- if (bulk_assay) bulk else sc$counts
        observed_time <- if (bulk_assay) time else sc$time
        values <- compare_methods(counts, observed_time, truth, period, seed = 5000L + i)
        det[[length(det) + 1L]] <- data.frame(seed, period, units, assay, n_samples = ncol(counts),
                                               n_cells = if (bulk_assay) NA_integer_ else sc$n_cells, values)
    }
    phases[[i]] <- data.frame(seed, period, units, phase_outcomes(truth, bulk, time, period))
    message("Completed seed ", seed)
}
detection <- do.call(rbind, det)
phase <- do.call(rbind, phases)
write.csv(do.call(rbind, designs), file.path(output, "sampling.csv"), row.names = FALSE)
write.csv(detection, file.path(output, "detection.csv"), row.names = FALSE)
write.csv(phase, file.path(output, "phase_errors.csv"), row.names = FALSE)
metrics <- c("auroc", "average_precision", "null_p05", "discoveries", "sensitivity",
             "sine_sensitivity", "pulse_sensitivity", "fdp")
print(aggregate(detection[metrics], detection[c("assay", "method")], mean), digits = 3)
print(aggregate(phase["error"], phase[c("units", "method")], function(x) c(median = median(x), mean = mean(x))))
writeLines(c(R.version.string, vapply(packages, function(pkg) paste(pkg, packageVersion(pkg)), character(1))),
           file.path(output, "versions.txt"))

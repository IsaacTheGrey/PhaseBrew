# From the checkout root: Rscript --vanilla inst/benchmarks/taufisher/run.R output
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "taufisher-output"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
bench <- "inst/benchmarks/taufisher"
source("inst/benchmarks/liver-transfer/helpers.R")
load_liver_functions()
stopifnot(requireNamespace("tauFisher", quietly = TRUE))
clock_ids <- read.csv(file.path(bench, "clock-symbols.csv"))
liver <- load_liver_data()

# tauFisher's marker selector supplements top-ranked genes with clock symbols.
# Use a common ID space for both methods. ARNTL is an alias of mouse BMAL1.
name_clocks <- function(x) {
    i <- match(rownames(x), clock_ids$ensembl)
    rownames(x)[!is.na(i)] <- clock_ids$symbol[i[!is.na(i)]]
    stopifnot(!anyDuplicated(rownames(x)))
    x
}
rna <- name_clocks(liver$rna$expression)     # log2(CPM + 0.5)
array <- name_clocks(liver$array$expression) # log2 RMA intensities
rna_meta <- liver$rna$samples
array_meta <- liver$array$samples
stopifnot(identical(rownames(rna), rownames(array)))

train_models <- function(train, samples, fold) {
    # Both methods select from the same training-expressed, assay-matched genes.
    train <- train[rowSums(train >= log2(1.5)) >= ceiling(ncol(train) / 2), , drop = FALSE]
    peaks <- fit_liver_panel(train, samples$hour)
    replicate_index <- match(samples$replicate, sort(unique(samples$replicate)))
    time_adj <- samples$hour + 24 * (replicate_index - 1L)
    i <- order(time_adj)
    cpm <- pmax(2^train[, i, drop = FALSE] - 0.5, 0)
    colnames(cpm) <- time_adj[i]
    stopifnot(!anyDuplicated(time_adj), all(diff(time_adj[i]) == 4))

    scratch <- tempfile("taufisher-jtk-")
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
    metadir <- file.path(scratch, "meta")
    tauFisher::run_metacycle(cpm, time_adj[i], file.path(scratch, "train.txt"), metadir,
                             method = "JTK", outputFile = TRUE)
    marker_file <- file.path(metadir, "meta2d_train.txt")
    genes <- tauFisher::find_periodic_genes(marker_file, rownames(cpm),
                                            per_method = "JTK", thres = 1)$JTK
    tau <- tauFisher::train_tauFisher(genes, cpm, time_adj[i],
                                      nrep = max(replicate_index), numbasis = 5)
    stopifnot(setequal(genes, tau$Genes))
    matched <- detect_rhythms(train[tau$Genes, , drop = FALSE], samples$hour,
                              period = 24, permutations = 0)
    stopifnot(all(matched$status == "ok"), all(is.finite(matched$phase)))
    matched_peaks <- setNames(matched$phase, matched$gene)
    markers <- rbind(data.frame(fold, panel = "PhaseBrew", gene = names(peaks),
                                peak_h = unname(peaks)),
                     data.frame(fold, panel = "tauFisher", gene = matched$gene, peak_h = matched$phase))
    metadata <- data.frame(fold, train_n = nrow(samples), eligible = nrow(train),
                           phasebrew_markers = length(peaks), taufisher_markers = length(tau$Genes),
                           taufisher_convergence = tau$Model$convergence)
    list(panels = list(PhaseBrew = peaks, tauFisher = matched_peaks),
         ref = train[union(names(peaks), tau$Genes), , drop = FALSE], time = samples$hour,
         tau = tau, markers = markers, metadata = metadata)
}

# Predictors accept no target metadata and see anonymous columns only.
predict_blind <- function(model, expression, assay) {
    colnames(expression) <- paste0("target", seq_len(ncol(expression)))
    predict_brew <- function(panel, method) {
        peaks <- model$panels[[panel]]
        result <- infer_phase(expression, peaks, reference_expression = model$ref,
                              reference_time = model$time, method = method)
        stopifnot(identical(result$sample, colnames(expression)),
                  all(is.finite(result$phase) == (result$status == "ok")))
        label <- if (method == "calibrated") "PhaseBrew" else "PhaseBrew within-specimen"
        data.frame(method = label, panel, estimate_h = result$phase, status = result$status)
    }
    brew <- c(lapply(names(model$panels), predict_brew, method = "calibrated"),
              lapply(names(model$panels), predict_brew, method = "within_specimen"))
    linear <- 2^expression[model$tau$Genes, , drop = FALSE]
    if (assay == "RNA") linear <- pmax(linear - 0.5, 0)
    tau <- tauFisher::test_tauFisher(model$tau$Genes, linear, rep(NA_real_, ncol(linear)),
                                     model$tau$PCA_embedding, model$tau$Model)
    stopifnot(nrow(tau) == ncol(expression), all(is.na(tau$truth)),
              all(is.finite(tau$predicted)), all(tau$predicted %in% 0:23))
    c(brew, list(data.frame(method = "tauFisher", panel = "tauFisher",
                            estimate_h = tau$predicted, status = "ok")))
}

evaluate <- function(model, expression, samples, assay, experiment, fold) {
    stopifnot(identical(colnames(expression), samples$sample))
    estimates <- predict_blind(model, expression, assay)
    do.call(rbind, lapply(estimates, function(estimate) {
        data.frame(experiment, fold, target_study = if (assay == "RNA") "GSE108688" else "GSE52333",
                   target_diet = samples$diet, sample = samples$sample, true_h = samples$hour,
                   estimate, abs_error_h = abs((estimate$estimate_h - samples$hour + 12) %% 24 - 12))
    }))
}

control <- rna_meta$diet == "NC"
all_chow <- train_models(rna[, control], rna_meta[control, ], "all_chow")
models <- list(all_chow)
results <- list(evaluate(all_chow, array, array_meta, "array", "external_array", "all_chow"),
                evaluate(all_chow, rna[, !control], rna_meta[!control, ], "RNA",
                         "held_out_diet_RNA", "all_chow"))
for (r in 1:3) {
    fold <- paste0("held_rep", r)
    train <- control & rna_meta$replicate != r
    test <- control & rna_meta$replicate == r
    stopifnot(!any(train & test), sum(test) == 6L)
    model <- train_models(rna[, train], rna_meta[train, ], fold)
    models[[length(models) + 1L]] <- model
    results[[length(results) + 1L]] <- evaluate(model, rna[, test], rna_meta[test, ], "RNA",
                                                "held_out_replicate_RNA", fold)
}

pred <- do.call(rbind, results)
pred <- pred[order(pred$experiment, pred$target_diet, pred$true_h, pred$sample, pred$method, pred$panel), ]
groups <- c("experiment", "target_study", "target_diet", "method", "panel")
summary <- do.call(rbind, lapply(split(pred, pred[groups], drop = TRUE), function(d) {
    stopifnot(nrow(d) == 18L, !anyDuplicated(d$sample))
    e <- d$abs_error_h[is.finite(d$abs_error_h)]
    data.frame(d[1, groups], n = nrow(d), n_predicted = length(e), median_h = median(e), mean_h = mean(e),
               rmse_h = sqrt(mean(e^2)), within_2h_n = sum(e <= 2))
}))
stopifnot(nrow(summary) == 20L, nrow(pred) == 360L)
write.csv(pred, file.path(out, "predictions.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(models, "[[", "markers")), file.path(out, "markers.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(models, "[[", "metadata")), file.path(out, "fits.csv"), row.names = FALSE)
pkgs <- c("tauFisher", "compareRhythms", "MetaCycle", "fda", "nnet")
writeLines(c(R.version.string, paste("PhaseBrew checkout version", read.dcf("DESCRIPTION")[1, "Version"]),
             paste(pkgs, vapply(pkgs, function(p) as.character(packageVersion(p)), character(1))),
             paste("Assay-matched unambiguous gene IDs", nrow(rna))),
           file.path(out, "versions.txt"))
print(summary, row.names = FALSE, digits = 3)

# The two benchmarks use the same gene identifiers, marker selection and
# reference calibration. Run from a checkout or with PhaseWeave installed.
load_liver_functions <- function() {
    files <- file.path("R", c("detect.R", "input.R", "phase.R", "intervals.R"))
    if (all(file.exists(files))) {
        for (f in files) sys.source(f, .GlobalEnv)
    } else {
        library(PhaseWeave)
    }
}

load_liver_data <- function() {
    if (!requireNamespace("compareRhythms", quietly = TRUE))
        stop("Install compareRhythms for the GSE108688 and GSE52333 expression matrices.")
    data("high_fat_diet_rnaseq", package = "compareRhythms", envir = environment())
    data("high_fat_diet_ma", package = "compareRhythms", envir = environment())
    samples <- function(expr) {
        ids <- colnames(expr)
        stopifnot(!anyDuplicated(ids), all(grepl("^(NC|HFD)_ZT(0|4|8|12|16|20)_[123]$", ids)))
        fields <- do.call(rbind, strsplit(ids, "_", fixed = TRUE))
        s <- data.frame(sample = ids, diet = fields[, 1L], hour = as.integer(sub("^ZT", "", fields[, 2L])),
                        replicate = as.integer(fields[, 3L]))
        stopifnot(nrow(s) == 36L, all(table(s$diet, s$hour, s$replicate) == 1L))
        s
    }
    base_ids <- function(expr) {
        ids <- sub("\\.[0-9]+$", "", rownames(expr))
        unique_id <- !duplicated(ids) & !duplicated(ids, fromLast = TRUE)
        rownames(expr) <- ids
        expr[unique_id & grepl("^ENSMUSG[0-9]+$", ids), , drop = FALSE]
    }
    # Normalize each library on all source genes before intersecting assay IDs.
    rna_full <- list(expression = normalize_counts(high_fat_diet_rnaseq),
                     samples = samples(high_fat_diet_rnaseq))
    rna <- base_ids(rna_full$expression)
    array <- base_ids(high_fat_diet_ma)
    common <- intersect(rownames(rna), rownames(array))
    list(rna_full = rna_full,
         rna = list(expression = rna[common, , drop = FALSE], samples = rna_full$samples),
         array = list(expression = array[common, , drop = FALSE], samples = samples(high_fat_diet_ma)))
}

fit_liver_panel <- function(expression, time, filter_rna = FALSE) {
    if (filter_rna) {
        # normalize_counts() returns log2(CPM + 0.5).
        expressed <- rowSums(expression >= log2(1.5)) >= ceiling(ncol(expression) / 2)
        expression <- expression[expressed, , drop = FALSE]
    }
    fit <- detect_rhythms(expression, time, period = 24, permutations = 0)
    fit <- fit[fit$status == "ok" & is.finite(fit$p_harmonic) & is.finite(fit$phase), ]
    fit <- fit[order(fit$p_harmonic, fit$gene), ]
    bins <- split(fit, floor(fit$phase / 4))
    stopifnot(length(bins) == 6L, all(vapply(bins, nrow, integer(1L)) >= 4L))
    panel <- do.call(rbind, lapply(bins, head, n = 4L))
    setNames(panel$phase, panel$gene)
}

liver_reference <- function(peaks, reference_expression, reference_time) {
    ref <- reference_expression[names(peaks), , drop = FALSE]
    # Match the comparator's panel to the exact markers PhaseWeave can use
    # on this assay. Calibration uses only timed reference specimens.
    calibrate <- get(".phase_calibration", envir = environment(infer_phase), inherits = FALSE)
    calibration <- calibrate(ref, reference_time, 2 * pi * ((peaks %% 24) / 24), 24)
    use <- is.finite(calibration$amplitude) & is.finite(calibration$baseline)
    list(peaks = peaks[use], expression = ref[use, , drop = FALSE], time = reference_time)
}

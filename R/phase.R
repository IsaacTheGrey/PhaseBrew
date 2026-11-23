# Validate gene identifiers before matching rows across assays and signatures.
.phase_ids <- function(ids, n, what) {
    if (length(ids) != n || anyNA(ids) || any(!nzchar(ids)) ||
        anyDuplicated(ids)) {
        stop(what, " must have unique, nonempty gene names.", call. = FALSE)
    }
}

.phase_vector <- function(x, what) {
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x)) {
        stop(what, " must be a named numeric vector.", call. = FALSE)
    }
    .phase_ids(names(x), length(x), what)
    x
}

.phase_assay <- function(x, what) {
    if (is.null(dim(x)) && is.numeric(x)) {
        x <- matrix(x, ncol = 1L, dimnames = list(names(x), NULL))
    }
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !ncol(x)) {
        stop(what, " must be a numeric genes-by-samples matrix.", call. = FALSE)
    }
    .phase_ids(rownames(x), nrow(x), what)
    if (any(is.infinite(x))) stop(what, " contains infinite values.", call. = FALSE)
    x
}

.phase_calibration <- function(reference, time, phase_angles, period) {
    reference <- .phase_assay(reference, "reference_expression")
    if (!is.numeric(time) || !is.null(dim(time)) ||
        length(time) != ncol(reference) || any(!is.finite(time))) {
        stop("reference_time must give one finite time per reference column.",
             call. = FALSE)
    }
    # Named times allow training columns to be reordered independently.
    if (!is.null(names(time))) {
        if (is.null(colnames(reference)) || anyDuplicated(colnames(reference)) ||
            anyDuplicated(names(time)) || !setequal(names(time), colnames(reference))) {
            stop("Named reference_time must match unique reference column names.",
                 call. = FALSE)
        }
        time <- time[colnames(reference)]
    }
    reference_angles <- 2 * pi * ((time %% period) / period)
    baseline <- amplitude <- rep(NA_real_, length(phase_angles))
    for (i in seq_along(phase_angles)) {
        gene <- names(phase_angles)[i]
        if (!gene %in% rownames(reference)) next
        y <- reference[gene, ]
        keep <- is.finite(y)
        if (sum(keep) < 3L) next
        wave <- cos(reference_angles[keep] - phase_angles[i])
        # A constant cosine makes the level and amplitude indistinguishable.
        if (diff(range(wave)) <= sqrt(.Machine$double.eps)) next
        model <- stats::lm.fit(cbind(1, wave), y[keep])
        if (model$rank < 2L) next
        amplitude_floor <- sqrt(.Machine$double.eps) * max(abs(y[keep]))
        if (model$coefficients[2L] <= amplitude_floor) next
        baseline[i] <- model$coefficients[1L]
        amplitude[i] <- model$coefficients[2L]
    }
    list(baseline = baseline, amplitude = amplitude)
}

infer_phase <- function(expression, gene_phases, period = 24,
                        reference_expression = NULL, reference_time = NULL,
                        baseline = NULL, amplitude = NULL, weights = NULL,
                        min_genes = 3L) {
    expression <- .phase_assay(expression, "expression")
    gene_phases <- .phase_vector(gene_phases, "gene_phases")
    if (!is.numeric(period) || length(period) != 1L ||
        !is.finite(period) || period <= 0) {
        stop("period must be one positive finite number.", call. = FALSE)
    }
    if (any(!is.finite(gene_phases))) {
        stop("gene_phases must be finite.", call. = FALSE)
    }
    if (!is.numeric(min_genes) || length(min_genes) != 1L ||
        !is.finite(min_genes) || min_genes < 2 || min_genes != floor(min_genes)) {
        stop("min_genes must be an integer of at least two.", call. = FALSE)
    }
    genes <- intersect(names(gene_phases), rownames(expression))
    angle <- 2 * pi * ((gene_phases[genes] %% period) / period)
    use_reference <- !is.null(reference_expression) || !is.null(reference_time)
    if (use_reference) {
        if (is.null(reference_expression) || is.null(reference_time) ||
            !is.null(baseline) || !is.null(amplitude)) {
            stop("Supply reference_expression and reference_time together, or ",
                 "supply baseline and amplitude.", call. = FALSE)
        }
        calibration <- .phase_calibration(reference_expression, reference_time,
                                          angle, period)
        baseline <- calibration$baseline
        amplitude <- calibration$amplitude
    } else {
        if (is.null(baseline) || is.null(amplitude)) {
            stop("Supply independent reference_expression and reference_time, ",
                 "or named baseline and amplitude vectors.", call. = FALSE)
        }
        baseline <- .phase_vector(baseline, "baseline")
        amplitude <- .phase_vector(amplitude, "amplitude")
        if (any(is.infinite(baseline)) || any(is.infinite(amplitude)) ||
            any(amplitude <= 0, na.rm = TRUE)) {
            stop("Available levels must be finite and amplitudes positive.",
                 call. = FALSE)
        }
        baseline <- baseline[genes]
        amplitude <- amplitude[genes]
    }
    if (is.null(weights)) {
        weights <- rep(1, length(genes))
    } else {
        weights <- .phase_vector(weights, "weights")
        if (any(!is.finite(weights) | weights < 0)) {
            stop("weights must be finite and nonnegative.", call. = FALSE)
        }
        weights <- weights[genes]
    }

    design <- cbind(cos(angle), sin(angle))
    expression <- expression[genes, , drop = FALSE]
    usable <- is.finite(baseline) & is.finite(amplitude) &
              is.finite(weights) & weights > 0
    samples <- colnames(expression)
    if (is.null(samples)) samples <- paste0("sample", seq_len(ncol(expression)))
    result <- data.frame(sample = samples, phase = NA_real_, n_genes = 0L,
                         signal = NA_real_, residual_rmse = NA_real_,
                         condition = NA_real_, status = "too_few_genes",
                         stringsAsFactors = FALSE)
    for (i in seq_len(ncol(expression))) {
        z <- (expression[, i] - baseline) / amplitude
        keep <- which(usable & is.finite(z))
        result$n_genes[i] <- length(keep)
        if (length(keep) < min_genes) next
        w <- weights[keep] / max(weights[keep])
        x <- design[keep, , drop = FALSE] * sqrt(w)
        # The ratio of singular values measures directional phase coverage.
        singular <- svd(x, nu = 0, nv = 0)$d
        condition <- singular[1L] / singular[2L]
        result$condition[i] <- condition
        if (!is.finite(condition) || condition > 1e4) {
            result$status[i] <- "poor_phase_coverage"
            next
        }
        y <- z[keep] * sqrt(w)
        model <- stats::lm.fit(x, y)
        beta <- model$coefficients
        signal <- sqrt(sum(beta^2))
        result$signal[i] <- signal
        result$residual_rmse[i] <- sqrt(sum(model$residuals^2) / sum(w))
        if (signal <= sqrt(.Machine$double.eps) * max(1, abs(z[keep]))) {
            result$status[i] <- "no_phase_signal"
            next
        }
        result$phase[i] <- ((atan2(beta[2L], beta[1L]) / (2 * pi)) %% 1 * period) %% period
        result$status[i] <- "ok"
    }
    result
}

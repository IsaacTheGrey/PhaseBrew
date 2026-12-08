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
    numeric_matrix <- inherits(x, "dMatrix")
    sparse <- numeric_matrix && inherits(x, "sparseMatrix")
    if (numeric_matrix) {
        if (!requireNamespace("Matrix", quietly = TRUE))
            stop("Install Matrix to use a Matrix expression assay.", call. = FALSE)
        if (!sparse) x <- as.matrix(x)
    }
    if (!(sparse || (is.matrix(x) && is.numeric(x))) || !nrow(x) || !ncol(x)) {
        stop(what, " must be a numeric genes-by-samples matrix.", call. = FALSE)
    }
    .phase_ids(rownames(x), nrow(x), what)
    values <- if (sparse) x@x else x
    if (any(is.infinite(values))) stop(what, " contains infinite values.", call. = FALSE)
    x
}

.phase_check_period <- function(period) {
    if (!is.numeric(period) || length(period) != 1L ||
        !is.finite(period) || period <= 0)
        stop("period must be one positive finite number.", call. = FALSE)
}

.phase_reference_angles <- function(reference, time, period) {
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
    2 * pi * ((time %% period) / period)
}

.phase_calibration <- function(reference, time, phase_angles, period) {
    reference <- .phase_assay(reference, "reference_expression")
    reference_angles <- .phase_reference_angles(reference, time, period)
    genes <- intersect(names(phase_angles), rownames(reference))
    reference <- as.matrix(reference[genes, , drop = FALSE])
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

# Unit-length, weighted contrasts across the markers of one specimen.
# Subtracting a measured value first keeps centering stable on shifted assays.
.phase_relative_profile <- function(y, w) {
    delta <- as.double(y) - y[which.max(w)]
    if (any(!is.finite(delta))) {
        y <- y / max(abs(y))
        delta <- y - y[which.max(w)]
    }
    span <- max(abs(delta))
    if (span == 0) return(rep(NA_real_, length(y)))
    delta <- delta / span
    contrast <- sqrt(w) * (delta - sum(w * delta))
    norm <- sqrt(sum(contrast^2))
    if (norm == 0) return(rep(NA_real_, length(y)))
    contrast / norm
}

# On the target's observed panel, learn a harmonic profile independently in
# each marker of the standardized training data, then invert its two directions.
.phase_relative_template <- function(reference, clock, w) {
    profiles <- vapply(seq_len(ncol(reference)), function(i)
        .phase_relative_profile(reference[, i], w), numeric(nrow(reference)))
    use <- is.finite(profiles[1L, ])
    times <- clock[use, , drop = FALSE]
    if (nrow(times) < 3L) return(list(status = "poor_reference_coverage"))
    time_sv <- svd(times, nu = 0L, nv = 0L)$d
    if (time_sv[3L] <= time_sv[1L] / 1e4)
        return(list(status = "poor_reference_coverage"))
    coefficients <- stats::lm.fit(times, t(profiles[, use, drop = FALSE]))$coefficients
    wave <- t(coefficients[2:3, , drop = FALSE])
    sv <- svd(wave, nu = 0L, nv = 0L)$d
    condition <- if (sv[2L] > 0) sv[1L] / sv[2L] else Inf
    # The profiles have unit norm, so an absolute cutoff also rejects the
    # roundoff left by fitting time-independent profiles in every marker.
    if (sv[2L] <= sqrt(.Machine$double.eps) || condition > 1e4)
        return(list(status = "poor_phase_coverage", condition = condition))
    list(status = "ok", condition = condition, baseline = coefficients[1L, ],
         qr = qr(wave))
}

.phase_within_specimen <- function(expression, reference, time, period, weights,
                                   min_genes, result) {
    reference <- .phase_assay(reference, "reference_expression")
    angle <- .phase_reference_angles(reference, time, period)
    clock <- cbind(1, cos(angle), sin(angle))
    genes <- intersect(rownames(expression)[is.finite(weights) & weights > 0],
                       rownames(reference))
    reference <- as.matrix(reference[genes, , drop = FALSE])
    genes <- genes[rowSums(!is.finite(reference)) == 0L]
    weights <- weights[match(genes, rownames(expression))]
    expression <- expression[genes, , drop = FALSE]
    reference <- reference[genes, , drop = FALSE]

    previous <- NULL
    for (i in seq_len(ncol(expression))) {
        keep <- which(is.finite(expression[, i]))
        result$n_genes[i] <- length(keep)
        if (length(keep) < min_genes) next
        # Reuse the fitted reference for consecutive matching panels. Holding
        # one fit also bounds memory when many specimens have distinct masks.
        if (!identical(keep, previous)) {
            w <- weights[keep] / max(weights[keep])
            w <- w / sum(w)
            fit <- .phase_relative_template(reference[keep, , drop = FALSE], clock, w)
            previous <- keep
        }
        result$status[i] <- fit$status
        if (!is.null(fit$condition)) result$condition[i] <- fit$condition
        if (fit$status != "ok") next
        profile <- .phase_relative_profile(expression[keep, i], w)
        if (anyNA(profile)) {
            result$status[i] <- "no_phase_signal"
            next
        }
        y <- profile - fit$baseline
        beta <- qr.coef(fit$qr, y)
        signal <- sqrt(sum(beta^2))
        result$signal[i] <- signal
        result$residual_rmse[i] <- sqrt(sum(qr.resid(fit$qr, y)^2))
        if (signal <= sqrt(.Machine$double.eps)) {
            result$status[i] <- "no_phase_signal"
            next
        }
        result$phase[i] <- ((atan2(beta[2L], beta[1L]) / (2 * pi)) %% 1 * period) %% period
    }
    result
}

infer_phase <- function(expression, gene_phases, period = 24,
                        reference_expression = NULL, reference_time = NULL,
                        baseline = NULL, amplitude = NULL, weights = NULL,
                        min_genes = 3L, method = c("calibrated", "within_specimen")) {
    method <- match.arg(method)
    expression <- .phase_assay(expression, "expression")
    if (method == "within_specimen" && is.character(gene_phases) &&
        is.null(dim(gene_phases)) && length(gene_phases)) {
        markers <- unname(gene_phases)
        .phase_ids(markers, length(markers), "gene_phases")
    } else {
        gene_phases <- .phase_vector(gene_phases, "gene_phases")
        markers <- names(gene_phases)
    }
    .phase_check_period(period)
    if (method == "calibrated" && any(!is.finite(gene_phases))) {
        stop("gene_phases must be finite.", call. = FALSE)
    }
    minimum <- if (method == "within_specimen") 3L else 2L
    if (!is.numeric(min_genes) || length(min_genes) != 1L ||
        !is.finite(min_genes) || min_genes < minimum || min_genes != floor(min_genes)) {
        stop("min_genes must be an integer of at least ", minimum, ".", call. = FALSE)
    }
    genes <- intersect(markers, rownames(expression))
    # Materialize only the selected marker panel from a single-cell assay.
    expression <- as.matrix(expression[genes, , drop = FALSE])
    if (is.null(weights)) {
        weights <- rep(1, length(genes))
    } else {
        weights <- .phase_vector(weights, "weights")
        if (any(!is.finite(weights) | weights < 0)) {
            stop("weights must be finite and nonnegative.", call. = FALSE)
        }
        weights <- weights[genes]
    }

    samples <- colnames(expression)
    if (is.null(samples)) samples <- paste0("sample", seq_len(ncol(expression)))
    result <- data.frame(sample = samples, phase = NA_real_, n_genes = 0L,
                         signal = NA_real_, residual_rmse = NA_real_,
                         condition = NA_real_, status = "too_few_genes",
                         stringsAsFactors = FALSE)
    if (method == "within_specimen") {
        if (is.null(reference_expression) || is.null(reference_time) ||
            !is.null(baseline) || !is.null(amplitude)) {
            stop("within_specimen requires reference_expression and reference_time ",
                 "and does not accept baseline or amplitude.", call. = FALSE)
        }
        return(.phase_within_specimen(expression, reference_expression, reference_time,
                                      period, weights, min_genes, result))
    }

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
    design <- cbind(cos(angle), sin(angle))
    usable <- is.finite(baseline) & is.finite(amplitude) &
              is.finite(weights) & weights > 0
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

infer_cell_phase <- function(counts, markers, reference_expression, reference_time,
                             period = 24, min_detected = 3L) {
    counts <- .pb_count_matrix(counts)
    .phase_ids(rownames(counts), nrow(counts), "counts")
    barcodes <- .pb_ids(colnames(counts), "Cell barcodes", unique_required = TRUE)
    sparse <- inherits(counts, "sparseMatrix")
    values <- if (sparse) counts@x else counts
    if (any(values != floor(values)))
        stop("Supply raw whole UMI counts.", call. = FALSE)
    if (!is.character(markers) || !is.null(dim(markers)) || !length(markers))
        stop("markers must be a character vector of gene IDs.", call. = FALSE)
    .phase_ids(markers, length(markers), "markers")
    if (!is.numeric(min_detected) || length(min_detected) != 1L ||
        !is.finite(min_detected) || min_detected < 3L || min_detected != floor(min_detected))
        stop("min_detected must be an integer of at least three.", call. = FALSE)
    .phase_check_period(period)
    reference <- .phase_assay(reference_expression, "reference_expression")
    .phase_reference_angles(reference, reference_time, period)
    genes <- Reduce(intersect, list(markers, rownames(counts), rownames(reference)))
    reference <- as.matrix(reference[genes, , drop = FALSE])
    if (any(reference < 0, na.rm = TRUE))
        stop("Supply reference markers on the nonnegative log1p(CP10k) scale.", call. = FALSE)
    usable <- rowSums(is.finite(reference)) == ncol(reference) &
              rowSums(reference > 0, na.rm = TRUE) > 0L
    genes <- genes[usable]
    panel <- counts[genes, , drop = FALSE]
    totals <- if (sparse) Matrix::colSums else base::colSums
    detected <- as.integer(totals(panel > 0))
    result <- data.frame(cell = barcodes, n_detected = detected, phase = NA_real_,
                         status = "too_few_detected", stringsAsFactors = FALSE)
    eligible <- detected >= min_detected
    if (any(eligible)) {
        depth <- totals(counts)[eligible]
        if (any(!is.finite(depth))) stop("Nonfinite cell library size.", call. = FALSE)
        expression <- as.matrix(panel[, eligible, drop = FALSE])
        expression <- log1p(1e4 * sweep(expression, 2L, depth, "/"))
        fit <- infer_phase(expression, genes, period, reference[usable, , drop = FALSE],
                           reference_time, method = "within_specimen")
        result$phase[eligible] <- fit$phase
        result$status[eligible] <- fit$status
    }
    result
}

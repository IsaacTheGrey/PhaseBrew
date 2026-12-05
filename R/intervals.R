# Use named biological specimen IDs to catch detectable leakage between splits.
.phase_interval_ids <- function(assay, label) {
    ids <- colnames(assay)
    if (!is.null(ids) && (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))) {
        stop(label, " must have distinct, nonempty specimen column names.", call. = FALSE)
    }
    ids
}

# Positive, pre-specified scale for comparing errors of easy and difficult fits.
# This is a difficulty score. Held-out phase errors give it its calibration.
.phase_difficulty <- function(fit, method = "calibrated") {
    angle <- atan2(fit$residual_rmse * fit$condition,
                   fit$signal * sqrt(fit$n_genes)) / (2 * pi)
    # Centering the within-specimen profile consumes another marker direction.
    exhausted <- if (method == "within_specimen") 3L else 2L
    angle[fit$n_genes <= exhausted] <- 0.25
    pmax(0.01, angle)
}

infer_phase_interval <- function(expression, gene_phases, calibration_expression,
                                 calibration_time, period = 24,
                                 reference_expression = NULL, reference_time = NULL,
                                 baseline = NULL, amplitude = NULL, weights = NULL,
                                 min_genes = 3L, coverage = 0.9,
                                 max_width = period / 2,
                                 method = c("calibrated", "within_specimen")) {
    method <- match.arg(method)
    expression <- .phase_assay(expression, "expression")
    calibration <- .phase_assay(calibration_expression, "calibration_expression")
    if (!is.numeric(period) || length(period) != 1L || !is.finite(period) || period <= 0)
        stop("period must be positive and finite.", call. = FALSE)
    if (!is.numeric(coverage) || length(coverage) != 1L || !is.finite(coverage) ||
        coverage <= 0 || coverage >= 1)
        stop("coverage must be a number strictly between zero and one.", call. = FALSE)
    if (!is.numeric(max_width) || length(max_width) != 1L || !is.finite(max_width) ||
        max_width <= 0 || max_width > period)
        stop("max_width must be positive and at most one period.", call. = FALSE)
    if (!is.numeric(calibration_time) || !is.null(dim(calibration_time)) ||
        length(calibration_time) != ncol(calibration) || any(!is.finite(calibration_time)))
        stop("Supply one finite known phase per calibration specimen.", call. = FALSE)

    target_ids <- .phase_interval_ids(expression, "expression")
    cal_ids <- .phase_interval_ids(calibration, "calibration_expression")
    ref_ids <- NULL
    if (!is.null(reference_expression)) {
        reference_expression <- .phase_assay(reference_expression, "reference_expression")
        ref_ids <- .phase_interval_ids(reference_expression, "reference_expression")
    }
    if (anyDuplicated(c(target_ids, cal_ids, ref_ids)))
        stop("Reference, calibration and target specimens need disjoint IDs.", call. = FALSE)
    if (!is.null(names(calibration_time))) {
        if (is.null(cal_ids) || anyDuplicated(names(calibration_time)) ||
            !setequal(names(calibration_time), cal_ids))
            stop("Named calibration_time must match calibration column names.", call. = FALSE)
        calibration_time <- calibration_time[cal_ids]
    }
    predict_phase <- function(assay) {
        infer_phase(assay, gene_phases, period, reference_expression, reference_time,
                    baseline, amplitude, weights, min_genes, method = method)
    }
    cal_fit <- predict_phase(calibration)
    target_fit <- predict_phase(expression)
    cal_ok <- cal_fit$status == "ok"
    n <- sum(cal_ok)
    # Distances are fractions of a cycle throughout, so wrapping at the
    # period boundary works for both daily and monthly clocks.
    delta <- abs(cal_fit$phase[cal_ok] / period -
                 (calibration_time[cal_ok] %% period) / period)
    scores <- pmin(delta, 1 - delta) / .phase_difficulty(cal_fit, method)[cal_ok]
    order_index <- ceiling((n + 1) * coverage)
    cutoff <- if (order_index <= n) sort(scores, partial = order_index)[order_index] else Inf
    radius <- rep(0.5, nrow(target_fit))
    ok <- target_fit$status == "ok"
    radius[ok] <- pmin(0.5, cutoff * .phase_difficulty(target_fit, method)[ok] +
                       8 * .Machine$double.eps)
    full <- radius >= 0.5
    center <- target_fit$phase / period
    lower <- ((center - radius) %% 1) * period
    upper <- ((center + radius) %% 1) * period
    lower[full] <- upper[full] <- 0
    width <- (2 * radius) * period
    target_fit$lower <- lower
    target_fit$upper <- upper
    target_fit$width <- width
    target_fit$wraps <- !full & lower > upper
    target_fit$full_circle <- full
    target_fit$coverage <- coverage
    target_fit$n_calibration <- n
    target_fit$interval_status <- ifelse(full, "full_circle",
                                          ifelse(width >= max_width, "wide", "ok"))
    target_fit
}

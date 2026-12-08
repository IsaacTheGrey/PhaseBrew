.pb_group_labels <- function(group, n, reference = NULL) {
    if (!is.atomic(group) || !is.null(dim(group)) || length(group) != n || anyNA(group))
        stop("group must contain one nonmissing label per specimen")
    labels <- if (is.factor(group)) levels(droplevels(group)) else unique(as.character(group))
    if (length(labels) < 2L || anyNA(labels) || any(!nzchar(trimws(labels))))
        stop("group must contain at least two observed groups with nonempty labels")
    if (is.null(reference)) {
        if (length(labels) > 2L)
            stop("Supply an explicit reference when comparing more than two groups.")
        reference <- labels[1L]
    }
    if (!is.character(reference) || length(reference) != 1L || !is.null(dim(reference)) ||
        !reference %in% labels)
        stop("reference must name one of the observed groups")
    c(unname(reference), setdiff(labels, reference))
}

# Extra weighted residual sum of squares when the selected coefficients are zero.
.pb_wald_ss <- function(beta, unscaled_cov) {
    sum(backsolve(chol(unscaled_cov), beta, transpose = TRUE)^2)
}

# Each group's two harmonic coefficients lie in the projection of a joint
# confidence ellipsoid. Its enclosing disk gives bounds even near zero signal.
.pb_wave_bounds <- function(beta, unscaled_cov, variance_cutoff, roundoff_ss, period) {
    amplitude <- sqrt(sum(beta^2))
    largest <- (sum(diag(unscaled_cov)) +
        sqrt((unscaled_cov[1, 1] - unscaled_cov[2, 2])^2 + 4 * unscaled_cov[1, 2]^2)) / 2
    radius <- sqrt(variance_cutoff * largest)
    # A precise direction can retain a signal even when the orthogonal
    # direction is poorly sampled. Test both on the weighted residual scale.
    if (.pb_wald_ss(beta, unscaled_cov) <= roundoff_ss) amplitude <- 0
    phase <- if (amplitude > 0) (((atan2(beta[2], beta[1]) / (2 * pi)) %% 1) * period) %% period else NA_real_
    halfwidth <- if (amplitude > radius) asin(radius / amplitude) * period / (2 * pi) else period / 2
    c(amplitude = amplitude, amp_low = max(0, amplitude - radius), amp_high = amplitude + radius,
      phase = unname(phase), phase_halfwidth = unname(halfwidth))
}

compare_rhythms <- function(counts, time, group, period = 24, reference = NULL,
                            covariates = NULL, donor = NULL, filter_low = TRUE, level = 0.95,
                            allow_fractional = FALSE) {
    n <- ncol(counts)
    if (length(n) != 1L || !is.numeric(time) || !is.null(dim(time)) ||
        length(time) != n || any(!is.finite(time))) {
        stop("time must contain one finite numeric collection time per count column")
    }
    if (!is.numeric(period) || length(period) != 1L || !is.finite(period) || period <= 0)
        stop("period must be one finite positive number")
    if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
        stop("level must be strictly between zero and one")
    labels <- .pb_group_labels(group, n, reference)
    if (!is.null(covariates) && (!(is.data.frame(covariates) || is.matrix(covariates)) ||
        nrow(covariates) != n)) stop("covariates must have one row per specimen")
    if (!is.null(donor)) {
        donor <- .pb_ids(donor, "Donor IDs")
        if (length(donor) != n) stop("Supply one donor ID per specimen.")
    }

    reference <- labels[1L]
    group <- as.character(group)
    results <- lapply(labels[-1L], function(comparison) {
        if (length(labels) > 2L) {
            keep <- group %in% c(reference, comparison)
            counts <- counts[, keep, drop = FALSE]
            time <- time[keep]
            group <- group[keep]
            if (!is.null(covariates)) covariates <- covariates[keep, , drop = FALSE]
            if (!is.null(donor)) donor <- donor[keep]
        }
        tryCatch(.pb_compare_pair(counts, time, group == comparison, period, reference,
                                  comparison, covariates, donor, filter_low, level, allow_fractional),
                 error = function(e) stop(comparison, " vs ", reference, ": ",
                                          conditionMessage(e), call. = FALSE))
    })
    result <- do.call(rbind, results)
    valid <- is.finite(result$p_diff)
    result$q_diff[valid] <- stats::p.adjust(result$p_diff[valid], method = "BH")
    result
}

.pb_compare_pair <- function(counts, time, other, period, reference, comparison,
                             covariates, donor, filter_low, level, allow_fractional) {
    n <- ncol(counts)
    harmonic <- .pb_clock_basis(time, period)
    for (in_group in list(!other, other)) {
        intercept <- matrix(1, sum(in_group), 1L)
        if (nrow(intercept) < 3L ||
            .pb_clock_rank(harmonic[in_group, , drop = FALSE], qr(intercept)) < 2L)
            stop("Each group must cover three identifiable phases of the supplied period.")
    }
    nuisance <- .pb_scale_nuisance(.pb_voom_covariates(covariates, n))
    design <- .pb_group_clock_design(nuisance, harmonic, other)
    index <- seq.int(ncol(design) - 3L, ncol(design))
    model <- .pb_voom_fit(counts, design, 4L, donor, filter_low,
                          allow_fractional = allow_fractional)
    result <- data.frame(gene = model$genes, reference = reference, comparison = comparison,
                         period = period, stringsAsFactors = FALSE)
    fields <- c("F", "p_diff", "q_diff", "amplitude_ref", "amp_low_ref", "amp_high_ref",
                "phase_ref", "phase_halfwidth_ref", "amplitude_comp", "amp_low_comp", "amp_high_comp",
                "phase_comp", "phase_halfwidth_comp", "amplitude_diff", "amplitude_diff_low",
                "amplitude_diff_high", "phase_shift", "phase_shift_halfwidth")
    values <- matrix(NA_real_, nrow(result), length(fields), dimnames = list(NULL, fields))
    status <- rep("filtered", nrow(result))
    rows <- which(model$keep)
    if (length(rows)) {
        fit <- model$fit
        df <- rep_len(fit$df.total, length(rows))
        variance_cutoff <- 4 * stats::qf(level, 4, df) * fit$s2.post
        delta <- cbind(-diag(2), diag(2))
        # GLS whitens the weighted design by the shared donor correlation.
        chol_cor <- .pb_donor_chol(model)
        for (i in seq_along(rows)) {
            row <- rows[i]
            status[row] <- "nonestimable"
            weighted <- design * sqrt(model$weights[i, ])
            if (!is.null(chol_cor)) weighted <- backsolve(chol_cor, weighted, transpose = TRUE)
            decomposition <- qr(weighted)
            beta <- unname(fit$coefficients[i, index])
            if (decomposition$rank < ncol(design) || any(!is.finite(beta)) ||
                !is.finite(fit$s2.post[i]) || fit$s2.post[i] <= 0) next
            positions <- match(index, decomposition$pivot)
            unscaled_cov <- chol2inv(qr.R(decomposition))[positions, positions]
            difference <- drop(delta %*% beta)
            difference_cov <- delta %*% unscaled_cov %*% t(delta)
            # The numerator is the extra sum of squares in the whitened fit.
            # A numerically zero interaction can look significant when both
            # this quantity and the residual variance are just roundoff.
            extra_ss <- .pb_wald_ss(difference, difference_cov)
            fitted_ss <- sum((weighted %*% fit$coefficients[i, ])^2)
            roundoff_ss <- .pb_roundoff_ss(fitted_ss, n)
            statistic <- if (extra_ss <= roundoff_ss) 0 else extra_ss / (2 * fit$s2.post[i])
            a <- .pb_wave_bounds(beta[1:2], unscaled_cov[1:2, 1:2], variance_cutoff[i], roundoff_ss, period)
            b <- .pb_wave_bounds(beta[3:4], unscaled_cov[3:4, 3:4], variance_cutoff[i], roundoff_ss, period)
            shift <- ((b["phase"] - a["phase"] + period / 2) %% period) - period / 2
            width <- min(period / 2, a["phase_halfwidth"] + b["phase_halfwidth"])
            values[row, ] <- c(statistic, stats::pf(statistic, 2, df[i], lower.tail = FALSE),
                               NA_real_, a, b, b["amplitude"] - a["amplitude"],
                               b["amp_low"] - a["amp_high"], b["amp_high"] - a["amp_low"],
                               shift, width)
            status[row] <- if (width >= period / 2) "phase_unresolved" else "ok"
        }
    }
    cbind(result, as.data.frame(values), status = status)
}

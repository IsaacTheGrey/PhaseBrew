# Each group's two harmonic coefficients lie in the projection of a joint
# confidence ellipsoid. Its enclosing disk gives bounds even near zero signal.
.pw_wave_bounds <- function(beta, covariance, cutoff, period) {
    amplitude <- sqrt(sum(beta^2))
    largest <- (sum(diag(covariance)) +
        sqrt((covariance[1, 1] - covariance[2, 2])^2 + 4 * covariance[1, 2]^2)) / 2
    radius <- sqrt(cutoff * largest)
    phase <- if (amplitude > 0) (atan2(beta[2], beta[1]) / (2 * pi) * period) %% period else NA_real_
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
    if (!is.atomic(group) || !is.null(dim(group)) || length(group) != n || anyNA(group))
        stop("group must contain one nonmissing label per count column")
    labels <- if (is.factor(group)) levels(droplevels(group)) else unique(as.character(group))
    if (length(labels) != 2L || any(!nzchar(labels))) stop("group must contain exactly two observed groups")
    if (is.null(reference)) reference <- labels[1L]
    if (!is.character(reference) || length(reference) != 1L || !reference %in% labels)
        stop("reference must name one of the observed groups")
    comparison <- setdiff(labels, reference)
    other <- as.character(group) == comparison
    harmonic <- .pw_clock_basis(time, period)
    for (in_group in list(!other, other)) {
        intercept <- matrix(1, sum(in_group), 1L)
        if (nrow(intercept) < 3L ||
            .pw_clock_rank(harmonic[in_group, , drop = FALSE], qr(intercept)) < 2L)
            stop("Each group must cover three identifiable phases of the supplied period.")
    }
    design <- cbind(.pw_scale_nuisance(.pw_voom_covariates(covariates, n)), other = as.numeric(other),
                    harmonic * !other, harmonic * other)
    index <- seq.int(ncol(design) - 3L, ncol(design))
    colnames(design)[index] <- c("ref_cos", "ref_sin", "comp_cos", "comp_sin")
    model <- .pw_voom_fit(counts, design, 4L, donor, filter_low,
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
        joint_cutoff <- 4 * stats::qf(level, 4, df)
        delta <- cbind(-diag(2), diag(2))
        # GLS whitens the weighted design by the shared donor correlation.
        chol_cor <- NULL
        if (!is.null(model$donor) && model$correlation != 0) {
            cor <- outer(as.character(model$donor), as.character(model$donor), "==") * model$correlation
            diag(cor) <- 1
            chol_cor <- chol(cor)
        }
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
            covariance <- unscaled_cov * fit$s2.post[i]
            difference <- drop(delta %*% beta)
            difference_cov <- delta %*% unscaled_cov %*% t(delta)
            standardized <- backsolve(chol(difference_cov), difference, transpose = TRUE)
            # The numerator is the extra sum of squares in the whitened fit.
            # A numerically zero interaction can look significant when both
            # this quantity and the residual variance are just roundoff.
            extra_ss <- sum(standardized^2)
            fitted_ss <- sum((weighted %*% fit$coefficients[i, ])^2)
            roundoff_ss <- (max(16, n) * .Machine$double.eps)^2 * fitted_ss
            statistic <- if (extra_ss <= roundoff_ss) 0 else extra_ss / (2 * fit$s2.post[i])
            a <- .pw_wave_bounds(beta[1:2], covariance[1:2, 1:2], joint_cutoff[i], period)
            b <- .pw_wave_bounds(beta[3:4], covariance[3:4, 3:4], joint_cutoff[i], period)
            shift <- ((b["phase"] - a["phase"] + period / 2) %% period) - period / 2
            width <- min(period / 2, a["phase_halfwidth"] + b["phase_halfwidth"])
            values[row, ] <- c(statistic, stats::pf(statistic, 2, df[i], lower.tail = FALSE),
                               NA_real_, a, b, b["amplitude"] - a["amplitude"],
                               b["amp_low"] - a["amp_high"], b["amp_high"] - a["amp_low"],
                               shift, width)
            status[row] <- if (width >= period / 2) "phase_unresolved" else "ok"
        }
    }
    valid <- is.finite(values[, "p_diff"])
    values[valid, "q_diff"] <- stats::p.adjust(values[valid, "p_diff"], method = "BH")
    cbind(result, as.data.frame(values), status = status)
}

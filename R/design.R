# Orthogonal bases with an absolute cutoff so round-off left by residualization
# cannot make a fully confounded harmonic appear estimable.
.pb_design_basis <- function(x, cutoff) {
    if (!ncol(x)) return(x)
    dec <- svd(x, nu = min(dim(x)), nv = 0)
    dec$u[, dec$d > cutoff, drop = FALSE]
}

.pb_design_resid <- function(x, basis) {
    x - basis %*% crossprod(basis, x)
}

.pb_design_overlap <- function(a, b) {
    if (!ncol(a) || !ncol(b)) return(NA_real_)
    min(1, svd(crossprod(a, b), nu = 0, nv = 0)$d[1L])
}

.pb_phase_gaps <- function(fraction, period) {
    # Round only the slots used for coverage. Include the arc across phase zero.
    slots <- sort(unique(round(fraction, 10L) %% 1))
    gaps <- diff(c(slots, slots[1L] + 1))
    largest <- which.max(gaps)
    list(n_phases = length(slots), gap_start = slots[largest] * period,
         gap_end = slots[largest %% length(slots) + 1L] * period,
         largest_gap = gaps[largest] * period, gap_fraction = gaps[largest])
}

.pb_group_clock_design <- function(nuisance, harmonic, other) {
    waves <- cbind(harmonic * !other, harmonic * other)
    colnames(waves) <- c("ref_cos", "ref_sin", "comp_cos", "comp_sin")
    cbind(nuisance, other = as.numeric(other), waves)
}

.pb_compare_schedule <- function(time, group, labels, covariates, periods, period_labels) {
    rows <- lapply(labels[-1L], function(comparison) {
        keep <- group %in% c(labels[1L], comparison)
        pair_time <- time[keep]
        other <- group[keep] == comparison
        groups <- list(!other, other)
        pair_covariates <- if (!is.null(covariates)) covariates[keep, , drop = FALSE]
        nuisance <- .pb_scale_nuisance(.pb_voom_covariates(pair_covariates, length(pair_time)))
        redundant_covariates <- qr(nuisance)$rank < ncol(nuisance)
        fixed <- cbind(nuisance, as.numeric(other))
        qr_fixed <- qr(fixed)
        do.call(rbind, lapply(seq_along(periods), function(i) {
            harmonic <- .pb_clock_basis(pair_time, periods[i])
            design <- .pb_group_clock_design(nuisance, harmonic, other)
            phase_rank <- vapply(groups, function(idx)
                .pb_clock_rank(harmonic[idx, , drop = FALSE], qr(matrix(1, sum(idx), 1L))),
                integer(1))
            fraction <- (pair_time %% periods[i]) / periods[i]
            ref_coverage <- .pb_phase_gaps(fraction[!other], periods[i])
            comp_coverage <- .pb_phase_gaps(fraction[other], periods[i])
            waves <- design[, -seq_len(ncol(fixed)), drop = FALSE]
            rank <- min(qr(design)$rank, qr_fixed$rank + .pb_clock_rank(waves, qr_fixed))
            residual_df <- length(pair_time) - rank
            status <- if (any(phase_rank < 2L)) "insufficient_group_coverage"
                else if (redundant_covariates) "redundant_covariates"
                else if (qr_fixed$rank < ncol(fixed)) "group_confounded_with_covariates"
                else if (rank < ncol(design)) "rhythm_confounded_with_covariates"
                else if (residual_df < 2L) "insufficient_residual_df"
                else "estimable"
            data.frame(reference = labels[1L], comparison = comparison, label = period_labels[i],
                       period = periods[i], n_ref = sum(!other), n_comp = sum(other),
                       n_phases_ref = ref_coverage$n_phases, n_phases_comp = comp_coverage$n_phases,
                       largest_gap_ref = ref_coverage$largest_gap,
                       largest_gap_comp = comp_coverage$largest_gap,
                       residual_df = residual_df, status = status)
        }))
    })
    do.call(rbind, rows)
}

check_design <- function(samples, periods = 24, time_col = "time",
                         covariates = NULL, alias_threshold = 0.95,
                         group = NULL, reference = NULL) {
    if (is.data.frame(samples)) {
        if (!is.character(time_col) || length(time_col) != 1L ||
            !time_col %in% names(samples)) stop("time_col must name a time column")
        time <- samples[[time_col]]
        if (is.character(group) && length(group) == 1L && group %in% names(samples))
            group <- samples[[group]]
        if (is.character(covariates)) {
            if (anyNA(covariates) || anyDuplicated(covariates) ||
                !all(covariates %in% names(samples)))
                stop("covariates must name distinct columns in samples")
            covariates <- samples[, covariates, drop = FALSE]
        }
    } else {
        time <- samples
    }
    if (!is.numeric(time) || !is.null(dim(time)) || !length(time) || any(!is.finite(time)))
        stop("supply one finite numeric collection time per specimen")
    if (!is.numeric(periods) || !is.null(dim(periods)) || !length(periods) ||
        any(!is.finite(periods)) || any(periods <= 0) || anyDuplicated(periods))
        stop("periods must be distinct finite positive durations")
    if (!is.numeric(alias_threshold) || length(alias_threshold) != 1L ||
        !is.finite(alias_threshold) || alias_threshold <= 0 || alias_threshold > 1)
        stop("alias_threshold must be in (0, 1]")
    if (!is.null(names(periods)) && (anyNA(names(periods)) ||
        any(!nzchar(names(periods))) || anyDuplicated(names(periods))))
        stop("period labels must be distinct and nonempty")
    labels <- names(periods)
    periods <- as.numeric(periods)
    if (is.null(labels)) labels <- as.character(periods)
    n <- length(time)
    if (!is.null(reference) && is.null(group)) stop("reference requires group")
    group_labels <- if (!is.null(group)) .pb_group_labels(group, n, reference)
    cutoff <- .pb_clock_cutoff(n)
    design <- .pb_scale_nuisance(.pb_nuisance(covariates, n))
    qr_nuisance <- qr(design)
    base <- qr.Q(qr_nuisance)[, seq_len(qr_nuisance$rank), drop = FALSE]
    intercept <- base[, 1L, drop = FALSE]
    nuisance <- base[, -1L, drop = FALSE]
    k <- length(periods)
    phases <- adjusted <- adjusted_basis <- vector("list", k)
    rows <- vector("list", k)
    for (i in seq_along(periods)) {
        p <- periods[i]
        fraction <- (time %% p) / p
        phases[[i]] <- data.frame(sample_index = seq_len(n), time = time,
                                  label = labels[i], period = p, phase = fraction * p)
        harmonic <- .pb_clock_basis(time, p)
        raw <- .pb_design_basis(.pb_design_resid(harmonic, intercept), cutoff)
        adjusted[[i]] <- .pb_design_resid(harmonic, base)
        adjusted_basis[[i]] <- .pb_design_basis(adjusted[[i]], cutoff)
        rows[[i]] <- data.frame(
            label = labels[i], period = p, span_cycles = diff(range(time)) / p,
            .pb_phase_gaps(fraction, p),
            phase_rank = ncol(raw), adjusted_rank = ncol(adjusted_basis[[i]]),
            nuisance_correlation = .pb_design_overlap(raw, nuisance))
    }
    coverage <- do.call(rbind, rows)
    full_basis <- .pb_design_basis(do.call(cbind, adjusted), cutoff)
    full_rank <- ncol(base) + ncol(full_basis)
    residual_df <- n - full_rank
    coverage$joint_rank_gain <- integer(k)
    coverage$other_correlation <- rep(NA_real_, k)
    coverage$status <- rep("estimable", k)
    for (i in seq_along(periods)) {
        other <- if (k > 1L) .pb_design_basis(do.call(cbind, adjusted[-i]), cutoff) else
            matrix(numeric(), n, 0L)
        conditional <- .pb_design_resid(adjusted[[i]], other)
        joint_gain <- max(0L, ncol(full_basis) - ncol(other))
        gain <- min(ncol(.pb_design_basis(conditional, cutoff)), joint_gain)
        cross <- .pb_design_overlap(adjusted_basis[[i]], other)
        nuisance_cor <- coverage$nuisance_correlation[i]
        coverage$joint_rank_gain[i] <- gain
        coverage$other_correlation[i] <- cross
        coverage$status[i] <- if (coverage$phase_rank[i] < 2L) "insufficient_phase_coverage"
            else if (coverage$adjusted_rank[i] < 2L) "confounded_with_covariates"
            else if (gain < 2L) "aliased_period"
            else if (ncol(base) < ncol(design)) "redundant_covariates"
            else if (residual_df <= 0) "no_residual_df"
            else if (residual_df < 2L) "insufficient_residual_df"
            else if (!is.na(nuisance_cor) && nuisance_cor >= alias_threshold) "near_confounding"
            else if (!is.na(cross) && cross >= alias_threshold) "near_alias"
            else "estimable"
    }
    pairs <- data.frame(label_1 = character(), label_2 = character(),
                        max_correlation = numeric(), flagged = logical())
    if (k > 1L) {
        indices <- utils::combn(k, 2L)
        corr <- apply(indices, 2L, function(ij)
            .pb_design_overlap(adjusted_basis[[ij[1L]]], adjusted_basis[[ij[2L]]]))
        pairs <- data.frame(label_1 = labels[indices[1L, ]], label_2 = labels[indices[2L, ]],
                            max_correlation = as.numeric(corr), flagged = corr >= alias_threshold)
    }
    model <- data.frame(n_samples = n, n_times = length(unique(time)), nuisance_rank = ncol(base),
                        joint_rank = full_rank, residual_df = residual_df)
    result <- list(coverage = coverage, alias = pairs, phases = do.call(rbind, phases),
                   model = model, alias_threshold = alias_threshold)
    if (!is.null(group)) result$comparison <- .pb_compare_schedule(
        time, as.character(group), group_labels, covariates, periods, labels)
    structure(result, class = "phasebrew_design")
}

print.phasebrew_design <- function(x, ...) {
    cat("Sampling design for", x$model$n_samples, "specimens at", x$model$n_times,
        "collection times\n")
    print(x$coverage[, c("label", "period", "span_cycles", "n_phases", "largest_gap",
                         "joint_rank_gain", "status")], row.names = FALSE, ...)
    if (!is.null(x$comparison)) print(x$comparison, row.names = FALSE, ...)
    invisible(x)
}

plot.phasebrew_design <- function(x, y = NULL, ...) {
    n <- nrow(x$coverage)
    layout <- grDevices::n2mfrow(n)
    old <- graphics::par(mfrow = layout, mar = c(3.3, 3.6, 3, 1))
    on.exit(graphics::par(old))
    plot_panel <- function(time, phase, period, label, reps, ...,
                           xlab = "Collection time", ylab = "Phase", ylim = c(0, period),
                           pch = 19, cex = sqrt(reps), main = paste("Period", label)) {
        graphics::plot(time, phase, xlab = xlab, ylab = ylab, ylim = ylim,
                       pch = pch, cex = cex, main = main, ...)
    }
    for (i in seq_len(n)) {
        period <- x$coverage$period[i]
        obs <- x$phases[x$phases$period == period, , drop = FALSE]
        ix <- !duplicated(obs$time)
        reps <- tabulate(match(obs$time, obs$time[ix]))
        plot_panel(obs$time[ix], obs$phase[ix], period, x$coverage$label[i], reps, ...)
    }
    invisible(x)
}

# Orthogonal bases with an absolute cutoff so round-off left by residualization
# cannot make a fully confounded harmonic appear estimable.
.pw_design_basis <- function(x, cutoff) {
    if (!ncol(x)) return(x)
    dec <- svd(x, nu = min(dim(x)), nv = 0)
    dec$u[, dec$d > cutoff, drop = FALSE]
}

.pw_design_resid <- function(x, basis) {
    x - basis %*% crossprod(basis, x)
}

.pw_design_overlap <- function(a, b) {
    if (!ncol(a) || !ncol(b)) return(NA_real_)
    min(1, svd(crossprod(a, b), nu = 0, nv = 0)$d[1L])
}

check_design <- function(samples, periods = 24, time_col = "time",
                         covariates = NULL, alias_threshold = 0.95) {
    if (is.data.frame(samples)) {
        if (!is.character(time_col) || length(time_col) != 1L ||
            !time_col %in% names(samples)) stop("time_col must name a time column")
        time <- samples[[time_col]]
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
    cutoff <- .pw_clock_cutoff(n)
    intercept <- matrix(1 / sqrt(n), n, 1L)
    design <- .pw_scale_nuisance(.pw_nuisance(covariates, n))
    # Center and scale the nuisance columns, excluding the intercept. This
    # makes diagnostics invariant to the units used for a continuous covariate.
    nuisance <- design[, -1L, drop = FALSE]
    if (ncol(nuisance)) {
        nuisance <- sweep(nuisance, 2L, colMeans(nuisance))
        magnitude <- sqrt(colSums(nuisance^2))
        nuisance <- sweep(nuisance[, magnitude > 0, drop = FALSE], 2L,
                          magnitude[magnitude > 0], "/")
    }
    nuisance <- .pw_design_basis(nuisance, sqrt(.Machine$double.eps))
    base <- cbind(intercept, nuisance)
    k <- length(periods)
    phases <- adjusted <- adjusted_basis <- vector("list", k)
    rows <- vector("list", k)
    for (i in seq_along(periods)) {
        p <- periods[i]
        fraction <- (time %% p) / p
        # Gap summaries use rounded slots; displayed positions retain the
        # original times. Harmonic rows merge floating representations of repeats.
        distinct <- sort(unique(round(fraction, 10L) %% 1))
        gaps <- diff(c(distinct, distinct[1L] + 1))
        largest <- which.max(gaps)
        phases[[i]] <- data.frame(sample_index = seq_len(n), time = time,
                                  label = labels[i], period = p, phase = fraction * p)
        angle <- 2 * pi * .pw_phase_fraction(time, p)
        harmonic <- cbind(cos(angle), sin(angle))
        raw <- .pw_design_basis(.pw_design_resid(harmonic, intercept), cutoff)
        adjusted[[i]] <- .pw_design_resid(harmonic, base)
        adjusted_basis[[i]] <- .pw_design_basis(adjusted[[i]], cutoff)
        rows[[i]] <- data.frame(
            label = labels[i], period = p, span_cycles = diff(range(time)) / p,
            n_phases = length(distinct), gap_start = distinct[largest] * p,
            gap_end = distinct[largest %% length(distinct) + 1L] * p,
            largest_gap = gaps[largest] * p, gap_fraction = gaps[largest],
            phase_rank = ncol(raw), adjusted_rank = ncol(adjusted_basis[[i]]),
            nuisance_correlation = .pw_design_overlap(raw, nuisance))
    }
    coverage <- do.call(rbind, rows)
    full_basis <- .pw_design_basis(do.call(cbind, adjusted), cutoff)
    full_rank <- ncol(base) + ncol(full_basis)
    residual_df <- n - full_rank
    coverage$joint_rank_gain <- integer(k)
    coverage$other_correlation <- rep(NA_real_, k)
    coverage$status <- rep("estimable", k)
    for (i in seq_along(periods)) {
        other <- if (k > 1L) .pw_design_basis(do.call(cbind, adjusted[-i]), cutoff) else
            matrix(numeric(), n, 0L)
        conditional <- .pw_design_resid(adjusted[[i]], other)
        joint_gain <- max(0L, ncol(full_basis) - ncol(other))
        gain <- min(ncol(.pw_design_basis(conditional, cutoff)), joint_gain)
        cross <- .pw_design_overlap(adjusted_basis[[i]], other)
        nuisance_cor <- coverage$nuisance_correlation[i]
        coverage$joint_rank_gain[i] <- gain
        coverage$other_correlation[i] <- cross
        coverage$status[i] <- if (coverage$phase_rank[i] < 2L) "insufficient_phase_coverage"
            else if (coverage$adjusted_rank[i] < 2L) "confounded_with_covariates"
            else if (gain < 2L) "aliased_period"
            else if (residual_df <= 0) "no_residual_df"
            else if (!is.na(nuisance_cor) && nuisance_cor >= alias_threshold) "near_confounding"
            else if (!is.na(cross) && cross >= alias_threshold) "near_alias"
            else "estimable"
    }
    pairs <- data.frame(label_1 = character(), label_2 = character(),
                        max_correlation = numeric(), flagged = logical())
    if (k > 1L) {
        indices <- utils::combn(k, 2L)
        corr <- apply(indices, 2L, function(ij)
            .pw_design_overlap(adjusted_basis[[ij[1L]]], adjusted_basis[[ij[2L]]]))
        pairs <- data.frame(label_1 = labels[indices[1L, ]], label_2 = labels[indices[2L, ]],
                            max_correlation = as.numeric(corr), flagged = corr >= alias_threshold)
    }
    model <- data.frame(n_samples = n, n_times = length(unique(time)), nuisance_rank = ncol(base),
                        joint_rank = full_rank, residual_df = residual_df)
    structure(list(coverage = coverage, alias = pairs, phases = do.call(rbind, phases),
                   model = model, alias_threshold = alias_threshold), class = c("phasebrew_design", "phaseweave_design"))
}

print.phasebrew_design <- function(x, ...) {
    cat("Sampling design for", x$model$n_samples, "specimens at", x$model$n_times,
        "collection times\n")
    print(x$coverage[, c("label", "period", "span_cycles", "n_phases", "largest_gap",
                         "joint_rank_gain", "status")], row.names = FALSE, ...)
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

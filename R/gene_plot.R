fit_rhythm_profiles <- function(expression, time, periods = 24,
                                method = c("harmonic", "voom"),
                                covariates = NULL, donor = NULL,
                                filter_low = TRUE, allow_fractional = FALSE) {
    method <- match.arg(method)
    if (length(dim(expression)) != 2L || any(dim(expression) == 0L))
        stop("expression must be a nonempty genes-by-specimens matrix.")
    design <- .pb_clock_design(time, ncol(expression), periods, covariates,
                               scale_nuisance = method == "voom")
    samples <- colnames(expression)
    if (is.null(samples)) samples <- paste0("sample", seq_along(time))
    samples <- .pb_ids(samples, "Specimen names", TRUE)
    coefficients <- weights <- correlation <- NULL
    if (method == "voom") {
        model <- .pb_voom_fit(expression, design, 2L * length(periods), donor, filter_low,
                              keep_expression = TRUE, allow_fractional = allow_fractional)
        if (is.null(model$fit)) stop("All genes were filtered by the voom model.")
        expression <- model$expression
        coefficients <- model$fit$coefficients
        weights <- model$weights
        correlation <- model$correlation
        genes <- model$genes
    } else {
        if (!isFALSE(allow_fractional) || !is.null(dim(allow_fractional)))
            stop("Use allow_fractional = FALSE for harmonic fits on normalized expression.")
        if (!is.null(donor)) stop("The donor correlation option requires method = 'voom'.")
        if (!is.matrix(expression) || !is.numeric(expression) || any(is.infinite(expression)))
            stop("Supply a numeric matrix of normalized expression with finite or missing values.")
        genes <- rownames(expression)
        if (is.null(genes)) genes <- as.character(seq_len(nrow(expression)))
        rownames(expression) <- .pb_ids(genes, "Gene IDs", TRUE)
    }
    structure(list(time = as.numeric(time), periods = periods, design = design,
                   method = method, genes = genes, expression = expression,
                   coefficients = coefficients, weights = weights, sample_id = samples,
                   donor = donor, correlation = correlation), class = "phasebrew_profile_fit")
}

# Redundant nuisance columns in a gene's complete cases can be discarded;
# all the requested clock coefficients must still be separately identifiable.
.pb_profile_lm <- function(y, design, n_nuisance) {
    ok <- is.finite(y)
    nuisance <- seq_len(n_nuisance)
    if (!any(ok)) stop("Gene has no observed values.")
    design[, nuisance] <- .pb_scale_nuisance(design[, nuisance, drop = FALSE], ok)
    qr0 <- qr(design[ok, nuisance, drop = FALSE])
    kept <- qr0$pivot[seq_len(qr0$rank)]
    columns <- c(kept, seq.int(n_nuisance + 1L, ncol(design)))
    subdesign <- design[ok, columns, drop = FALSE]
    center <- mean(y[ok])
    fitted <- stats::lm.fit(subdesign, y[ok] - center)
    harmonic <- design[ok, -nuisance, drop = FALSE]
    if (fitted$rank < ncol(subdesign) || fitted$df.residual < 1L ||
        .pb_clock_rank(harmonic, qr0) < ncol(harmonic))
        stop("Observed specimens cannot estimate these clocks with residual degrees of freedom.")
    beta <- numeric(ncol(design))
    beta[columns] <- fitted$coefficients
    beta[1L] <- beta[1L] + center
    estimable <- rep(TRUE, nrow(design))
    dropped <- setdiff(nuisance, kept)
    if (length(dropped) && any(!ok)) {
        # A redundant nuisance column may become independent on held-out
        # rows, e.g. a batch that was never observed for this gene.
        known <- design[, kept, drop = FALSE]
        aliased <- design[, dropped, drop = FALSE]
        mapping <- qr.coef(qr(known[ok, , drop = FALSE]), aliased[ok, , drop = FALSE])
        difference <- known[!ok, , drop = FALSE] %*% mapping - aliased[!ok, , drop = FALSE]
        tolerance <- sqrt(.Machine$double.eps) * apply(abs(aliased), 2L, max)
        estimable[!ok] <- rowSums(sweep(abs(difference), 2L, tolerance, ">")) == 0L
    }
    list(beta = beta, estimable = estimable, design = design)
}

gene_profile <- function(fit, gene, period = fit$periods[1L]) {
    if (!inherits(fit, "phasebrew_profile_fit")) stop("Supply a fit from fit_rhythm_profiles().")
    if (!is.character(gene) || length(gene) != 1L || is.na(gene) || !gene %in% fit$genes)
        stop("gene must name one input gene.")
    if (length(period) != 1L || !is.numeric(period) || !period %in% fit$periods)
        stop("period must be one of the fitted numeric periods.")
    row <- match(gene, rownames(fit$expression))
    if (is.na(row)) stop("The requested gene was filtered by the voom model.")
    d <- fit$design
    y <- as.numeric(fit$expression[row, ])
    periods <- as.numeric(fit$periods)
    k <- length(periods)
    n_nuisance <- ncol(d) - 2L * k
    if (fit$method == "voom") {
        beta <- as.numeric(fit$coefficients[row, ])
        estimable <- rep(TRUE, nrow(d))
    } else {
        model <- .pb_profile_lm(y, d, n_nuisance)
        d <- model$design
        beta <- model$beta
        estimable <- model$estimable
    }
    nuisance <- drop(d[, seq_len(n_nuisance), drop = FALSE] %*% beta[seq_len(n_nuisance)])
    baseline <- mean(nuisance[is.finite(y)])
    clock_beta <- matrix(beta[-seq_len(n_nuisance)], nrow = 2)
    fitted_y <- drop(d %*% beta)
    fitted_y[!estimable] <- NA_real_
    j <- match(period, periods)
    ix <- n_nuisance + 2L * (j - 1L) + 1:2
    chosen <- drop(d[, ix, drop = FALSE] %*% clock_beta[, j])
    samples <- data.frame(sample_id = fit$sample_id, time = fit$time,
                          phase = fit$time %% period, observed = y, fitted = fitted_y,
                          residual = y - fitted_y, elapsed_value = y - nuisance + baseline,
                          phase_value = y - fitted_y + baseline + chosen)
    if (!is.null(fit$donor)) samples$donor <- as.character(fit$donor)
    if (!is.null(fit$weights)) samples$weight <- as.numeric(fit$weights[row, ])
    span <- range(fit$time)
    n_grid <- min(100001, max(241, ceiling(diff(span) / min(periods) * 32) + 1))
    elapsed <- seq(span[1], span[2], length.out = n_grid)
    elapsed_curve <- data.frame(time = elapsed,
        value = baseline + drop(.pb_clock_basis(elapsed, periods) %*% as.vector(clock_beta)))
    folded <- seq(0, period, length.out = 241L)
    phase_curve <- data.frame(phase = folded,
        value = baseline + drop(.pb_clock_basis(folded, period) %*% clock_beta[, j]))
    # Scale before squaring so amplitude stays accurate in the input units.
    size <- apply(abs(clock_beta), 2L, max)
    scaled <- sweep(clock_beta, 2L, ifelse(size > 0, size, 1), "/")
    amp <- size * sqrt(colSums(scaled^2))
    peak <- (((atan2(clock_beta[2, ], clock_beta[1, ]) / (2*pi)) %% 1) * periods) %% periods
    scale <- if (fit$method == "voom") max(1, abs(beta[1L])) else max(abs(y), na.rm = TRUE)
    negligible <- amp <= 16 * .Machine$double.eps * scale
    if (fit$method == "voom") {
        # A partial clock's coefficients can be numerically unstable on a
        # narrow arc. Check the same reduced-model residual as the voom test.
        root_weights <- sqrt(fit$weights[row, ])
        weighted <- cbind(y, d) * root_weights
        chol_cor <- .pb_donor_chol(fit)
        if (!is.null(chol_cor)) weighted <- backsolve(chol_cor, weighted, transpose = TRUE)
        roundoff_ss <- .pb_roundoff_ss(sum(weighted[, 1L]^2), nrow(d))
        for (i in seq_len(k)) {
            cols <- 1L + n_nuisance + 2L * (i - 1L) + 1:2
            reduced <- qr(weighted[, -c(1L, cols), drop = FALSE])
            if (sum(qr.resid(reduced, weighted[, 1L])^2) <= roundoff_ss) negligible[i] <- TRUE
        }
    }
    peak[negligible] <- NA_real_
    components <- data.frame(period = periods, cosine = clock_beta[1, ], sine = clock_beta[2, ],
                             amplitude = amp, peak = peak)
    metadata <- data.frame(gene = gene, method = fit$method, period = unname(period),
                           baseline = baseline, n_observed = sum(is.finite(y)),
                           n_missing = sum(is.na(y)), nuisance_terms = n_nuisance - 1L)
    structure(list(samples = samples, elapsed_curve = elapsed_curve, phase_curve = phase_curve,
                   components = components, metadata = metadata), class = "phasebrew_gene_profile")
}

# Dodge replicated times deterministically on the display only, preserving the
# exact x positions in all export tables. Keep adjacent time groups disjoint.
.pb_plot_positions <- function(x, limits) {
    distinct <- sort(unique(x))
    left <- c(Inf, diff(distinct))
    right <- c(diff(distinct), Inf)
    width <- pmin(diff(limits) * 0.012, 0.3 * pmin(left, right))
    groups <- split(seq_along(x), match(x, distinct))
    for (idx in groups) if (length(idx) > 1L) {
        j <- match(x[idx[1L]], distinct)
        x[idx] <- seq(max(limits[1L], distinct[j] - width[j]),
                      min(limits[2L], distinct[j] + width[j]), length.out = length(idx))
    }
    x
}

plot.phasebrew_gene_profile <- function(x, y = NULL, view = c("both", "elapsed", "phase"),
                                         time_unit = NULL, label_samples = FALSE, ...) {
    view <- match.arg(view)
    if (!is.null(time_unit) && (!is.character(time_unit) || length(time_unit) != 1L ||
                                is.na(time_unit))) stop("time_unit must be a single label.")
    if (!is.logical(label_samples) || length(label_samples) != 1L || is.na(label_samples))
        stop("label_samples must be TRUE or FALSE.")
    views <- if (view == "both") c("elapsed", "phase") else view
    if (length(views) == 2L) {
        old <- graphics::par(mfrow = c(1, 2), mar = c(4.1, 4.2, 3.1, 1))
        on.exit(graphics::par(old))
    }
    s <- x$samples
    m <- x$metadata
    unit <- if (is.null(time_unit) || !nzchar(time_unit)) "" else paste0(" (", time_unit, ")")
    y_label <- if (m$method == "voom") "Expression (log2 CPM)" else "Expression"
    for (v in views) {
        elapsed <- v == "elapsed"
        xvar <- if (elapsed) "time" else "phase"
        curve <- if (elapsed) x$elapsed_curve else x$phase_curve
        xx <- s[[xvar]]
        yy <- if (elapsed) s$elapsed_value else s$phase_value
        limits <- range(c(xx, curve[[xvar]]))
        xlab <- paste0(if (elapsed) "Elapsed time" else "Cycle phase", unit)
        label <- if (elapsed) "Elapsed time" else paste("Period", format(m$period))
        adjusted <- m$nuisance_terms > 0 || (!elapsed && nrow(x$components) > 1L)
        defaults <- list(x = limits, y = range(c(yy, curve$value), finite = TRUE),
                         type = "n", bty = "l", las = 1, main = paste(m$gene, label, sep = " | "),
                         xlab = xlab, ylab = if (adjusted) paste("Adjusted", tolower(y_label)) else y_label)
        args <- utils::modifyList(defaults, list(...))
        do.call(graphics::plot, args)
        graphics::abline(h = m$baseline, col = "grey83", lty = 3)
        graphics::lines(curve[[xvar]], curve$value, col = "#1D5F73", lwd = 2)
        observed <- is.finite(yy)
        positions <- .pb_plot_positions(xx, limits)
        graphics::points(positions[observed], yy[observed], pch = 21, bg = "#DEA35C",
                         col = "#633F20", cex = 0.85)
        if (any(!observed)) graphics::rug(positions[!observed], col = "grey45")
        if (label_samples) graphics::text(positions[observed], yy[observed],
                                          s$sample_id[observed], pos = 3, cex = 0.65)
    }
    invisible(x)
}

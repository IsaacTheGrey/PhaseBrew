.pw_nuisance <- function(covariates, n, trim_factors = TRUE) {
    design <- matrix(1, n, 1L)
    if (!is.null(covariates)) {
        if (!(is.data.frame(covariates) || is.matrix(covariates)) || nrow(covariates) != n)
            stop("covariates must have one row per sample")
        covariates <- as.data.frame(covariates)
        if (anyNA(covariates)) stop("covariates contain missing values")
        varying <- vapply(covariates, function(x) length(unique(x)) > 1L, logical(1))
        if (any(varying)) {
            covariates <- covariates[, varying, drop = FALSE]
            design <- stats::model.matrix(~ ., covariates)
            if (trim_factors) {
                # Subsetting keeps the old factor contrasts, including any
                # custom coding. Retain their span on the observed levels.
                unused <- vapply(covariates, function(x)
                    is.factor(x) && any(tabulate(x, nlevels(x)) == 0L), logical(1))
                keep <- rep(TRUE, ncol(design))
                for (j in which(unused)) {
                    cols <- which(attr(design, "assign") == j)
                    block <- cbind(1, design[, cols, drop = FALSE])
                    decomposition <- qr(.pw_scale_nuisance(block))
                    kept <- decomposition$pivot[seq_len(decomposition$rank)]
                    keep[cols] <- (seq_along(cols) + 1L) %in% kept
                }
                design <- design[, keep, drop = FALSE]
            }
        }
    }
    if (any(!is.finite(design))) stop("covariates must produce a finite model matrix")
    unname(design)
}

# An affine transformation of a nuisance column preserves its span with the
# intercept. Bound each column before QR so its origin or units cannot hide it.
.pw_scale_nuisance <- function(design, observed = seq_len(nrow(design))) {
    for (j in seq_len(ncol(design))[-1L]) {
        x <- design[, j]
        limits <- range(x[observed])
        if (!is.finite(diff(limits))) {
            # Opposite-sign finite extremes can have an unrepresentable range.
            x <- x / 2
            limits <- limits / 2
        }
        span <- diff(limits)
        # A covariate constant on observed specimens can differ on held-out
        # specimens. Preserve that distinction for profile estimability.
        design[, j] <- if (span == 0) as.numeric(x != limits[1L]) else (x - limits[1L]) / span
    }
    design
}

# Successive splits avoid collisions from concatenated categorical labels or rounded times.
.pw_strata <- function(design, blocks) {
    groups <- list(seq_len(nrow(design)))
    fields <- as.list(as.data.frame(design))
    if (!is.null(blocks)) fields <- c(fields, list(blocks))
    for (field in fields) {
        ids <- match(field, unique(field))
        if (length(unique(ids)) > 1L)
            groups <- unname(do.call(c, lapply(groups, function(i) split(i, ids[i]))))
    }
    groups
}

.pw_logbf <- function(r2, d, k, g) {
    -0.5 * k * log1p(g) - 0.5 * d * log1p(-g / (1 + g) * pmin(r2, 1))
}

.pw_mixbf <- function(r2, r2_full, d, k, g) {
    first <- .pw_logbf(r2, d, 2L, g)
    if (k == 2L) return(first)
    second <- .pw_logbf(r2_full, d, k, g)
    hi <- pmax(first, second)
    hi + log1p(exp(-abs(first - second))) - log(2)
}

# Compute all permutation scores for one small batch of genes in a matrix multiply.
.pw_scores <- function(basis, response) {
    crossprod(response, basis)^2
}

# Each harmonic has unit amplitude before nuisance adjustment. An absolute
# cutoff at that scale prevents round-off in a vanishing column from being
# counted as another independent sine or cosine. The largest possible column
# norm is sqrt(n), and the underlying lm.fit/limma QR tolerance is 1e-7.
.pw_clock_cutoff <- function(n) sqrt(n) * 1e-7

.pw_clock_rank <- function(harmonic, nuisance_qr) {
    residual <- qr.resid(nuisance_qr, harmonic)
    sum(svd(residual, nu = 0L, nv = 0L)$d > .pw_clock_cutoff(nrow(harmonic)))
}

.pw_phase_fraction <- function(time, period) {
    fraction <- (time %% period) / period
    if (!length(time)) return(fraction)
    # A time constructed as period * elapsed_cycles carries rounding error
    # proportional to elapsed_cycles. Cap merging at the 10-decimal precision
    # used by the schedule's phase-slot summary.
    tolerance <- pmin(1e-10, 8 * .Machine$double.eps * pmax(1, abs(time) / period))
    fraction[pmin(fraction, 1 - fraction) <= tolerance] <- 0
    idx <- order(fraction)
    gaps <- diff(fraction[idx])
    distinct <- gaps > pmax(tolerance[idx][-1L], tolerance[idx][-length(idx)])
    if (all(distinct | gaps == 0)) return(fraction)

    slots <- integer(length(idx))
    slots[idx] <- cumsum(c(TRUE, distinct))
    # Use the most precisely measured representative for each repeated phase.
    earliest <- order(abs(time), time)
    representatives <- earliest[!duplicated(slots[earliest])]
    fraction[representatives[match(slots, slots[representatives])]]
}

.pw_permutation_pvalues <- function(harmonic, ranked, bayes) {
    harmonic <- round(harmonic, 12L)
    ranked <- round(ranked, 12L)
    bayes <- round(bayes, 12L)
    n <- length(ranked)
    rank_count <- sum(ranked >= ranked[1L])
    best_count <- min(sum(harmonic >= harmonic[1L]), rank_count, sum(bayes >= bayes[1L]))
    if (best_count == n) return(c(rank_count / n, 1))

    # A permutation contributes if any upper-tail rank is <= best_count.
    # Select a single order statistic in each margin. The strict comparison
    # excludes a whole tie group when its largest rank crosses the boundary.
    boundary <- n - best_count
    qualifies <- function(x) x > sort.int(x, partial = boundary)[boundary]
    omnibus <- mean(qualifies(harmonic) | qualifies(ranked) | qualifies(bayes))
    c(rank_count / n, omnibus)
}

.pw_permutation_tests <- function(y, ranked, basis, groups, b, d) {
    n <- nrow(y)
    k <- ncol(basis)
    # Within-stratum permutations commute with the nuisance projection. We can
    # permute the orthonormal Fourier basis once and reuse it across genes.
    ordering <- seq_len(n)
    shuffled <- matrix(0, n, k * (b + 1L))
    shuffled[, seq_len(k)] <- basis
    for (j in seq_len(b)) {
        for (ii in groups) if (length(ii) > 1L) ordering[ii] <- ii[sample.int(length(ii))]
        shuffled[, j * k + seq_len(k)] <- basis[ordering, , drop = FALSE]
    }
    first <- seq.int(1L, ncol(shuffled), by = k)
    result <- matrix(NA_real_, ncol(y), 2L)
    # Bound intermediate gene-by-permutation matrices to a few MiB each.
    chunk_size <- max(1L, min(128L, floor(500000 / ncol(shuffled))))
    for (start in seq.int(1L, ncol(y), by = chunk_size)) {
        cols <- seq.int(start, min(ncol(y), start + chunk_size - 1L))
        components <- .pw_scores(shuffled, y[, cols, drop = FALSE])
        harm <- components[, first, drop = FALSE] + components[, first + 1L, drop = FALSE]
        full <- harm
        if (k == 4L) full <- full + components[, first + 2L, drop = FALSE] +
            components[, first + 3L, drop = FALSE]
        bayes <- .pw_mixbf(harm, full, d, k, n)
        components <- .pw_scores(shuffled, ranked[, cols, drop = FALSE])
        rank_score <- components[, first, drop = FALSE]
        for (j in seq_len(k - 1L)) rank_score <- rank_score + components[, first + j, drop = FALSE]
        for (i in seq_along(cols)) {
            result[cols[i], ] <- .pw_permutation_pvalues(harm[i, ], rank_score[i, ], bayes[i, ])
        }
    }
    result
}

# Fit genes sharing a missingness pattern against exactly the same design.
.pw_fit_group <- function(values, time, period, design, blocks, permutations, result) {
    n <- length(time)
    result$n <- n
    result$status <- "insufficient_design"
    if (n < 4L) return(result)
    fraction <- .pw_phase_fraction(time, period)
    angle <- 2 * pi * fraction
    harmonic <- cbind(cos(angle), sin(angle))
    nuisance_rows <- design
    design <- .pw_scale_nuisance(design)
    null <- qr(design)
    design <- design[, null$pivot[seq_len(null$rank)], drop = FALSE]
    null <- qr(design)
    d <- n - null$rank
    fit <- qr(cbind(design, harmonic))
    if (d <= 2L || fit$rank != null$rank + 2L || .pw_clock_rank(harmonic, null) < 2L)
        return(result)
    both <- cbind(harmonic, cos(2 * angle), sin(2 * angle))
    extended <- qr(cbind(design, both))
    k <- if (d > 4L && extended$rank == null$rank + 4L && .pw_clock_rank(both, null) == 4L)
        4L else 2L
    basis <- qr.Q(if (k == 4L) extended else fit)[, null$rank + seq_len(k), drop = FALSE]
    y <- t(values)
    # Exact power-of-two rescaling keeps squared norms in range. Restore
    # expression units for amplitude after the scale-free inferential steps.
    peak <- apply(abs(y), 2L, max)
    scale <- 2 ^ pmin(1023, floor(log2(peak)))
    scale[peak == 0] <- 1
    y <- sweep(y, 2L, scale, "/")
    y <- sweep(y, 2L, colMeans(y))
    resid <- qr.resid(null, y)
    ss <- colSums(resid^2)
    keep <- which(ss > .Machine$double.eps^2 * max(1, n^2) * colSums(y^2))
    result$status <- "constant_after_adjustment"
    if (!length(keep)) return(result)
    result$status[keep] <- "ok"
    y <- y[, keep, drop = FALSE]
    residual_unit <- sweep(resid[, keep, drop = FALSE], 2L, sqrt(ss[keep]), "/")
    coef <- qr.coef(fit, y)[null$rank + 1:2, , drop = FALSE]
    result$amplitude[keep] <- sqrt(colSums(coef^2)) * scale[keep]
    phase <- ((atan2(coef[2L, ], coef[1L, ]) / (2 * pi)) %% 1) * period
    phase[phase >= period] <- 0
    scores <- crossprod(basis, residual_unit)^2
    r2 <- pmin(1, colSums(scores[1:2, , drop = FALSE]))
    phase[r2 <= (.Machine$double.eps * n)^2] <- NA_real_
    result$phase[keep] <- phase
    rss_full <- colSums(qr.resid(fit, y)^2)
    f <- ((d - 2) / 2) * (ss[keep] * r2) / rss_full
    result$p_harmonic[keep] <- stats::pf(f, 2, d - 2, lower.tail = FALSE)
    result$log_bf[keep] <- .pw_mixbf(r2, colSums(scores), d, k, n)
    if (!permutations) return(result)
    groups <- .pw_strata(nuisance_rows, blocks)
    groups <- groups[vapply(groups, function(i) any(fraction[i] != fraction[i[1L]]), logical(1))]
    if (!length(groups)) {
        result$status[keep] <- "no_exchangeable_times"
        return(result)
    }
    # QR can leave last-bit differences in basis rows for identical clocks
    # and nuisances. Give equivalent assignments exactly the same score.
    for (i in groups) {
        first <- match(fraction[i], fraction[i])
        basis[i, ] <- basis[i[first], , drop = FALSE]
    }
    ranks <- vapply(seq_len(ncol(y)), function(j) rank(values[keep[j], ]), numeric(n))
    rank_resid <- qr.resid(null, ranks)
    norm <- sqrt(colSums(rank_resid^2))
    degenerate <- norm <= n * .Machine$double.eps * sqrt(colSums(ranks^2))
    rank_resid[, degenerate] <- 0
    norm[degenerate] <- 1
    perm <- .pw_permutation_tests(residual_unit, sweep(rank_resid, 2L, norm, "/"),
                                  basis, groups, permutations, d)
    result$p_rank[keep] <- perm[, 1L]
    result$p_omnibus[keep] <- perm[, 2L]
    result
}

.pw_bh_crossing <- function(resolution) {
    rank <- resolution$first_possible_rank
    if (is.na(rank)) "no rank can cross" else paste("the earliest possible crossing is rank", rank)
}

detect_rhythms <- function(expr, time, period = 24, covariates = NULL, blocks = NULL,
                           permutations = 999L, seed = 1L) {
    if (!is.matrix(expr) || !is.numeric(expr) || !all(dim(expr) > 0L))
        stop("expr must be a nonempty numeric genes-by-samples matrix")
    if (any(is.infinite(expr))) stop("expr contains infinite values")
    if (!is.numeric(time) || !is.null(dim(time)) || length(time) != ncol(expr) || any(!is.finite(time)))
        stop("time must contain one finite numeric collection time per sample")
    if (!is.numeric(period) || length(period) != 1L || !is.finite(period) || period <= 0)
        stop("period must be one finite positive number")
    if (!is.numeric(permutations) || length(permutations) != 1L || !is.finite(permutations) ||
        permutations < 0 || permutations >= .Machine$integer.max || permutations != floor(permutations))
        stop("permutations must be a nonnegative integer")
    if (!is.null(blocks) && (!is.atomic(blocks) || !is.null(dim(blocks)) ||
        length(blocks) != ncol(expr) || anyNA(blocks))) stop("blocks must identify a block for each sample")
    if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        abs(seed) > .Machine$integer.max || seed != floor(seed))) stop("seed must be an integer or NULL")
    # Keep every original contrast for exchangeability, including when a
    # gene-specific fit drops a numerically redundant column.
    design <- .pw_nuisance(covariates, ncol(expr), trim_factors = FALSE)
    if (permutations > 0) {
        plan <- permutation_resolution(nrow(expr), permutations)
        denominator <- format(as.double(permutations) + 1, scientific = FALSE)
        message("The omnibus permutation plan for BH 0.05 has a p-value floor of 1/", denominator,
                " (", format(plan$p_floor, digits = 4), "). If every input gene is tested (n = ",
                nrow(expr), "), ", .pw_bh_crossing(plan), ".")
    }
    if (permutations > 0 && !is.null(seed)) {
        saved_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        on.exit(if (is.null(saved_seed)) rm(".Random.seed", envir = .GlobalEnv) else
            assign(".Random.seed", saved_seed, envir = .GlobalEnv))
        set.seed(seed)
    }
    genes <- rownames(expr)
    if (is.null(genes)) genes <- as.character(seq_len(nrow(expr)))
    result <- data.frame(gene = genes, period = period, n = 0L, amplitude = NA_real_,
                         phase = NA_real_, p_harmonic = NA_real_, p_rank = NA_real_,
                         log_bf = NA_real_, p_omnibus = NA_real_, status = "insufficient_design",
                         stringsAsFactors = FALSE)
    available <- !is.na(expr)
    patterns <- if (all(available)) list(seq_len(nrow(expr))) else
        split(seq_len(nrow(expr)), apply(available, 1L, function(x) paste(which(x), collapse = ",")))
    for (ii in patterns) {
        ok <- available[ii[1L], ]
        result[ii, ] <- .pw_fit_group(expr[ii, ok, drop = FALSE], time[ok], period,
                                      design[ok, , drop = FALSE], blocks[ok], permutations,
                                      result[ii, , drop = FALSE])
    }
    for (method in c("harmonic", "rank", "omnibus")) {
        p <- result[[paste0("p_", method)]]
        result[[paste0("q_", method)]] <- stats::p.adjust(p, "BH", n = sum(!is.na(p)))
    }
    n_tests <- sum(is.finite(result$p_omnibus))
    if (n_tests > 0L) {
        resolution <- if (n_tests == nrow(expr)) plan else permutation_resolution(n_tests, permutations)
        attr(result, "permutation_resolution") <- resolution
        if (n_tests < nrow(expr)) {
            message(n_tests, " of ", nrow(expr),
                    " input genes yielded an omnibus p-value. At BH 0.05 in the tested family, ",
                    .pw_bh_crossing(resolution), ".")
        }
    } else if (permutations > 0) {
        message("No input gene yielded an omnibus p-value.")
    }
    result
}

# Plan the Monte Carlo budget for a BH step-up test. The bound is optimistic
# for restricted permutations and for statistics with tied permutation scores.
permutation_resolution <- function(n_tests, permutations = 999L, fdr = 0.05,
                                   target_rank = 1L) {
    whole <- function(x, minimum) {
        is.numeric(x) && length(x) == 1L && is.finite(x) &&
            x >= minimum && x == floor(x)
    }
    if (!whole(n_tests, 1)) stop("n_tests must be one positive integer.")
    if (!whole(permutations, 1)) stop("permutations must be one positive integer.")
    if (!whole(target_rank, 1) || target_rank > n_tests)
        stop("target_rank must be an integer from 1 to n_tests.")
    if (!is.numeric(fdr) || length(fdr) != 1L || !is.finite(fdr) || fdr <= 0 || fdr >= 1)
        stop("fdr must be a single number strictly between 0 and 1.")
    # Search whole numbers using the same operation order as p.adjust("BH").
    # Inverting the inequality with ceiling() can miss an inclusive cutoff.
    first_passing <- function(upper, passes) {
        if (!passes(upper)) return(Inf)
        lower <- 0
        while (upper - lower > 1) {
            mid <- floor(lower + (upper - lower) / 2)
            # Above 2^53, consecutive representable doubles can be >1 apart.
            if (mid <= lower || mid >= upper) break
            if (passes(mid)) upper <- mid else lower <- mid
        }
        upper
    }
    p_floor <- 1 / (as.double(permutations) + 1)
    threshold <- fdr * target_rank / n_tests
    first_rank <- first_passing(as.double(n_tests), function(k) (n_tests / k) * p_floor <= fdr)
    adjustment <- n_tests / target_rank
    upper_budget <- min(.Machine$double.xmax, ceiling(2 * adjustment / fdr))
    min_budget <- first_passing(upper_budget, function(b) adjustment * (1 / (b + 1)) <= fdr)
    data.frame(n_tests, permutations, fdr, p_floor,
               first_possible_rank = if (is.finite(first_rank)) first_rank else NA_real_,
               target_rank, bh_threshold = threshold,
               min_permutations = min_budget)
}

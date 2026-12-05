# Collect replicates at each elapsed time, then find visits one period apart.
.pw_repeat_schedule <- function(time, period) {
    ord <- order(time)
    at <- as.double(time[ord])
    # Allow roundoff from arithmetic on elapsed times, with the same cap on
    # cycle-relative error as .pw_phase_fraction(). Use observed time differences
    # for matching so large absolute time origins cannot round a subcycle to one.
    tol <- pmin(1e-10 * period, 8 * .Machine$double.eps * pmax(period, abs(at)))
    start <- logical(length(at))
    start[1L] <- TRUE
    anchor <- 1L
    for (i in seq_along(at)[-1L]) {
        # Compare with the first specimen in the visit to avoid merging a
        # chain of near-neighbors into one arbitrarily long collection.
        if (at[i] - at[anchor] > max(tol[i], tol[anchor])) {
            start[i] <- TRUE
            anchor <- i
        }
    }
    members <- split(ord, cumsum(start))
    at <- at[start]
    tol <- tol[start]
    n <- length(at)
    late <- integer(n)
    previous <- 0L
    j <- 2L
    for (i in seq_len(n - 1L)) {
        j <- max(j, i + 1L)
        while (j <= n && (at[j] - at[i]) - period < -max(tol[i], tol[j])) j <- j + 1L
        if (j > n) break
        if ((at[j] - at[i]) - period > max(tol[i], tol[j])) next
        if (j == previous || (j < n && abs((at[j + 1L] - at[i]) - period) <=
                             max(tol[i], tol[j + 1L]))) {
            stop("Ambiguous one-period match between distinct collection times.")
        }
        late[i] <- j
        previous <- j
    }
    early <- which(late > 0L)
    list(time = at, members = members, early = early, late = late[early])
}

check_repeated_phase <- function(expression, time, period = 24, group = NULL,
                                 threshold = 1, min_replicates = 1L) {
    if (!is.matrix(expression) || !is.numeric(expression) || !all(dim(expression) > 0L))
        stop("expression must be a nonempty numeric genes-by-specimens matrix.")
    if (any(is.infinite(expression))) stop("expression contains infinite values.")
    if (!is.numeric(time) || !is.null(dim(time)) || length(time) != ncol(expression) ||
        any(!is.finite(time))) stop("Supply one finite elapsed time per specimen.")
    if (!is.numeric(period) || !is.null(dim(period)) || length(period) != 1L ||
        !is.finite(period) || period <= 0) stop("period must be one finite positive duration.")
    if (!is.numeric(threshold) || !is.null(dim(threshold)) || length(threshold) != 1L ||
        !is.finite(threshold) || threshold < 0) stop("threshold must be one finite nonnegative number.")
    if (!is.numeric(min_replicates) || !is.null(dim(min_replicates)) || length(min_replicates) != 1L ||
        !is.finite(min_replicates) || min_replicates < 1 || min_replicates != floor(min_replicates))
        stop("min_replicates must be one positive integer.")
    if (is.null(group)) group <- rep("all", ncol(expression))
    group <- .pw_ids(group, "Group labels")
    if (length(group) != ncol(expression)) stop("Supply one group label per specimen.")
    genes <- rownames(expression)
    if (is.null(genes)) genes <- as.character(seq_len(nrow(expression)))
    genes <- .pw_ids(genes, "Gene IDs", TRUE)

    # Typed empty tables also describe a schedule with no comparable visits.
    key <- data.frame(group = character(), time_early = numeric(), time_late = numeric())
    counts <- data.frame(n_early = integer(), n_late = integer())
    summaries <- list(data.frame(key, counts, n_features = integer(), median_difference = numeric(),
                                 median_abs_difference = numeric(), n_at_threshold = integer(),
                                 fraction_at_threshold = numeric()))
    features <- list(data.frame(key, gene = character(), counts, mean_early = numeric(),
                                mean_late = numeric(), difference = numeric()))
    sample_groups <- split(seq_along(group), factor(group, levels = unique(group)))
    for (cols in sample_groups) {
        label <- group[cols[1L]]
        schedule <- .pw_repeat_schedule(time[cols], period)
        for (pair in seq_along(schedule$early)) {
            visits <- c(schedule$early[pair], schedule$late[pair])
            samples <- schedule$members[visits]
            measurements <- lapply(samples, function(ix) {
                x <- expression[, cols[ix], drop = FALSE]
                n <- as.integer(rowSums(!is.na(x)))
                avg <- rowMeans(x, na.rm = TRUE)
                avg[n == 0L] <- NA_real_
                list(n = n, mean = avg)
            })
            early <- measurements[[1L]]
            late <- measurements[[2L]]
            keep <- early$n >= min_replicates & late$n >= min_replicates
            difference <- rep(NA_real_, length(genes))
            difference[keep] <- late$mean[keep] - early$mean[keep]
            if (any(!is.finite(difference[keep])))
                stop("A mean difference exceeds the finite numeric range. Rescale expression.")
            observed <- difference[keep]
            above <- sum(abs(observed) >= threshold)
            key <- data.frame(group = label, time_early = schedule$time[visits[1L]],
                              time_late = schedule$time[visits[2L]])
            k <- length(summaries) + 1L
            summaries[[k]] <- data.frame(key, n_early = length(samples[[1L]]),
                                         n_late = length(samples[[2L]]), n_features = length(observed),
                                         median_difference = stats::median(observed),
                                         median_abs_difference = stats::median(abs(observed)),
                                         n_at_threshold = above,
                                         fraction_at_threshold = if (length(observed)) above / length(observed) else NA_real_)
            features[[k]] <- data.frame(key, gene = genes, n_early = early$n, n_late = late$n,
                                        mean_early = early$mean, mean_late = late$mean, difference,
                                        row.names = NULL)
        }
    }
    list(summary = do.call(rbind, summaries), features = do.call(rbind, features))
}

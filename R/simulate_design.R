.pw_sim_parameter <- function(x, name, lengths, lower = 0, upper = Inf,
                              positive = FALSE, integer = FALSE) {
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) %in% lengths ||
        any(!is.finite(x)) || any(x < lower | x > upper) ||
        (positive && any(x <= 0)) || (integer && any(x != floor(x)))) {
        stop("Invalid ", name, ". Check its length and range.", call. = FALSE)
    }
}

.pw_sim_schedule <- function(x, time_col, dropout) {
    if (is.data.frame(x)) {
        if (!time_col %in% names(x)) stop("Missing schedule column: ", time_col)
        if ("dropout" %in% names(x)) dropout <- x[["dropout"]]
        x <- x[[time_col]]
    }
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)))
        stop("Each schedule needs one finite numeric collection time per planned specimen.")
    .pw_sim_parameter(dropout, "dropout", c(1L, length(x)), upper = 1)
    # Assign the shared random draws to the same (time, loss probability)
    # pairs even if equivalent plans were imported in different row orders.
    loss <- rep_len(dropout, length(x))
    idx <- order(x, loss)
    data.frame(time = as.numeric(x[idx]), dropout = as.numeric(loss[idx]))
}

# Generate one profile per specimen. The identities, phases and amplitudes
# of rhythmic genes are fixed across all schedules for the current iteration.
.pw_sim_counts <- function(time, periods, truth, peaks, amplitude, mean_count, dispersion) {
    signal <- matrix(0, nrow(truth), length(time))
    for (i in seq_along(periods)) {
        if (!any(truth[, i])) next
        idx <- which(truth[, i])
        frac <- (time %% periods[i]) / periods[i]
        wave <- cos(2 * pi * outer(peaks[idx, i], frac, "-"))
        signal[idx, ] <- signal[idx, , drop = FALSE] + amplitude[i] * wave
    }
    mu <- mean_count * 2^signal
    mu <- sweep(mu, 2L, exp(stats::rnorm(length(time), sd = 0.25)), "*")
    if (any(!is.finite(mu))) stop("Nonfinite simulated means; reduce amplitude or mean_count.")
    # R uses the Poisson limit for size = Inf when dispersion = 0.
    matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / dispersion),
           nrow(truth), dimnames = list(rownames(truth), NULL))
}

.pw_sim_metrics <- function(truth, wrong, called, error, tested) {
    positives <- sum(truth)
    tp <- sum(called & truth)
    fp <- sum(called & !truth)
    e <- error[is.finite(error)]
    data.frame(planted = positives, tested = sum(tested), true_calls = tp,
               false_calls = fp, wrong_clock_pairs = sum(wrong), phase_estimates = length(e),
               power = if (positives) tp / positives else NA_real_,
               fdp = fp / max(1, tp + fp),
               wrong_clock_rate = if (any(wrong)) sum(called & wrong) / sum(wrong) else NA_real_,
               phase_estimable_rate = if (positives) length(e) / positives else NA_real_,
               phase_error_fraction = if (length(e)) mean(e) else NA_real_)
}

.pw_sim_trial <- function(plan, periods, truth, peaks, amplitude, mean_count,
                          dispersion, fdr, noise_seed) {
    set.seed(noise_seed)
    time <- plan$time[stats::runif(nrow(plan)) >= plan$dropout]
    k <- length(periods)
    # Use the same gene-by-period BH family in every schedule, including
    # all-zero observed genes (p=1). A failed experiment produces no calls.
    called <- tested <- matrix(FALSE, nrow(truth), k)
    error <- matrix(NA_real_, nrow(truth), k)
    status <- "ok"
    reason <- NA_character_
    if (length(time) < 2L * k + 3L) {
        status <- "insufficient_specimens"
    } else {
        design <- check_design(time, periods)
        if (any(design$coverage$joint_rank_gain < 2L)) status <- "unidentifiable"
    }
    if (status == "ok") {
        counts <- .pw_sim_counts(time, periods, truth, peaks, amplitude, mean_count, dispersion)
        fit <- tryCatch(detect_rhythms_voom(counts, time, periods, filter_low = FALSE),
                        error = identity)
        if (inherits(fit, "error")) {
            status <- "fit_failed"
            reason <- conditionMessage(fit)
        } else {
            tested[] <- is.finite(fit$p_voom)
            p <- fit$p_voom
            p[!is.finite(p)] <- 1
            called[] <- stats::p.adjust(p, method = "BH") <= fdr
            fraction <- matrix(fit$phase, nrow(truth), k)
            fraction <- sweep(fraction, 2L, periods, "/")
            error <- abs((fraction - peaks + 0.5) %% 1 - 0.5)
            error[!truth] <- NA_real_
            if (!any(tested)) status <- "no_testable_genes"
        }
    }
    wrong <- !truth & (rowSums(truth) > 0L)
    all <- .pw_sim_metrics(truth, wrong, called, error, tested)
    specific <- lapply(seq_len(k), function(i) {
        row <- .pw_sim_metrics(truth[, i], wrong[, i], called[, i], error[, i],
                               tested[, i])
        row$phase_error <- row$phase_error_fraction * periods[i]
        row
    })
    list(n_observed = length(time), status = status, reason = reason, all = all,
         specific = do.call(rbind, specific))
}

.pw_sim_summary <- function(runs) {
    row <- data.frame(schedule = runs$schedule[1L], n_planned = runs$n_planned[1L],
                      n_sim = nrow(runs), n_fit = sum(runs$status == "ok"),
                      fit_rate = mean(runs$status == "ok"),
                      mean_n_observed = mean(runs$n_observed),
                      mean_true_calls = mean(runs$true_calls),
                      mean_false_calls = mean(runs$false_calls))
    fields <- c("power", "fdp", "wrong_clock_rate", "phase_error_fraction", "phase_estimable_rate")
    if ("period" %in% names(runs)) {
        row$period <- runs$period[1L]
        row$period_label <- runs$period_label[1L]
        fields <- c(fields, "phase_error")
    }
    for (field in fields) {
        values <- runs[[field]][is.finite(runs[[field]])]
        row[[field]] <- if (length(values)) mean(values) else NA_real_
        row[[paste0(field, "_mcse")]] <- if (length(values) > 1L)
            stats::sd(values) / sqrt(length(values)) else NA_real_
    }
    row
}

simulate_design <- function(schedules, periods = 24, n_sim = 50L, n_genes = 300L,
                            rhythmic_fraction = 0.2, amplitude = 1, mean_count = 100,
                            dispersion = 0.15, dropout = 0, fdr = 0.05, seed = 1L,
                            time_col = "time") {
    if (!is.list(schedules) || is.data.frame(schedules) || !length(schedules))
        stop("schedules must be a named list of collection schedules.")
    ids <- .pw_ids(names(schedules), "Schedule names", unique_required = TRUE)
    if (!is.character(time_col) || length(time_col) != 1L || is.na(time_col) || !nzchar(time_col))
        stop("time_col must be one nonempty column name.")
    scalar_max <- .Machine$integer.max
    .pw_sim_parameter(n_genes, "n_genes", 1L, 2, scalar_max, integer = TRUE)
    .pw_sim_parameter(n_sim, "n_sim", 1L, 1, scalar_max, integer = TRUE)
    .pw_sim_parameter(seed, "seed", 1L, 0, scalar_max, integer = TRUE)
    .pw_sim_parameter(fdr, "fdr", 1L, upper = 1, positive = TRUE)
    if (fdr >= 1) stop("fdr must be strictly below 1.")
    if (!length(periods) || !is.numeric(periods) || !is.null(dim(periods)) ||
        any(!is.finite(periods) | periods <= 0) || anyDuplicated(periods))
        stop("periods must be distinct positive finite numbers.")
    k <- length(periods)
    labels <- names(periods)
    if (is.null(labels)) labels <- as.character(periods)
    .pw_ids(labels, "Period labels", unique_required = TRUE)
    .pw_sim_parameter(rhythmic_fraction, "rhythmic_fraction", c(1L, k), upper = 1)
    .pw_sim_parameter(amplitude, "amplitude", c(1L, k), positive = TRUE)
    .pw_sim_parameter(mean_count, "mean_count", c(1L, n_genes), positive = TRUE)
    .pw_sim_parameter(dispersion, "dispersion", c(1L, n_genes))
    .pw_sim_parameter(dropout, "dropout", 1L, upper = 1)
    plans <- lapply(schedules, .pw_sim_schedule, time_col = time_col, dropout = dropout)
    if (!requireNamespace("limma", quietly = TRUE) || !requireNamespace("edgeR", quietly = TRUE))
        stop("Install limma and edgeR to simulate and fit count time courses.")
    amplitude <- rep_len(amplitude, k)
    n_planted <- round(rep_len(rhythmic_fraction, k) * n_genes)
    saved_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(if (is.null(saved_seed)) rm(".Random.seed", envir = .GlobalEnv) else
        assign(".Random.seed", saved_seed, envir = .GlobalEnv))
    set.seed(seed)
    seeds <- matrix(sample.int(scalar_max, 2 * as.double(n_sim), replace = TRUE), nrow = 2L)
    runs <- specific <- vector("list", length(plans) * as.double(n_sim))
    genes <- paste0("gene", seq_len(n_genes))
    index <- 0L
    for (b in seq_len(n_sim)) {
        set.seed(seeds[1L, b])
        truth <- matrix(FALSE, n_genes, k, dimnames = list(genes, labels))
        for (i in seq_len(k)) truth[sample.int(n_genes, n_planted[i]), i] <- TRUE
        peaks <- matrix(stats::runif(n_genes * as.double(k)), n_genes, k)
        for (id in ids) {
            index <- index + 1L
            z <- .pw_sim_trial(plans[[id]], periods, truth, peaks, amplitude, mean_count,
                               dispersion, fdr, seeds[2L, b])
            key <- data.frame(schedule = id, iteration = b, n_planned = nrow(plans[[id]]),
                              n_observed = z$n_observed, status = z$status, reason = z$reason)
            runs[[index]] <- cbind(key, z$all)
            specific[[index]] <- cbind(key[rep(1L, k), , drop = FALSE],
                                       period = unname(periods), period_label = labels, z$specific)
        }
    }
    runs <- do.call(rbind, runs)
    period_runs <- do.call(rbind, specific)
    schedule_groups <- factor(runs$schedule, levels = ids)
    period_groups <- (match(period_runs$schedule, ids) - 1L) * as.double(k) +
        match(period_runs$period, periods)
    summary <- do.call(rbind, lapply(split(runs, schedule_groups), .pw_sim_summary))
    by_period <- do.call(rbind, lapply(split(period_runs, period_groups), .pw_sim_summary))
    rownames(summary) <- rownames(by_period) <- rownames(period_runs) <- NULL
    settings <- list(periods = periods, n_sim = n_sim, n_genes = n_genes, fdr = fdr,
                     seed = seed, rhythmic_fraction = rhythmic_fraction, amplitude = amplitude,
                     mean_count = mean_count, dispersion = dispersion, schedules = plans)
    structure(list(summary = summary, by_period = by_period, runs = runs,
                   period_runs = period_runs, settings = settings),
              class = c("phasebrew_simulation", "phaseweave_simulation"))
}

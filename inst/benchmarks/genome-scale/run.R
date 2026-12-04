# Run from the PhaseWeave source directory. The optional second argument
# selects "permutation" or "voom" to reproduce just that part of the run.
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1L]] else "genome-scale-output"
engine <- if (length(args) >= 2L) match.arg(args[[2L]], c("all", "permutation", "voom")) else "all"
dir.create(output, showWarnings = FALSE, recursive = TRUE)
for (f in c("input.R", "detect.R")) source(file.path("R", f))
if (engine != "permutation") source("R/voom.R")

simulate_bulk <- function(seed, prevalence) {
    set.seed(seed)
    g <- 20000L
    strata <- rep(c("sinusoid", "asymmetric", "outlier", "low_count"), each = g / 4L)
    # Each stratum also has representative null genes under the same noise model.
    positive <- rep(FALSE, g)
    for (s in unique(strata)) {
        idx <- which(strata == s)
        if (prevalence > 0) positive[sample(idx, size = length(idx) * prevalence)] <- TRUE
    }
    times <- seq(0, 48, length.out = 14) + runif(14, -0.7, 0.7)
    times <- times - min(times)
    time <- rep(times, sample(c(rep(1L, 3), rep(2L, 5), rep(3L, 6))))
    library_scale <- exp(rnorm(length(time), sd = 0.28))
    mean_count <- exp(runif(g, log(20), log(250)))
    low <- strata == "low_count"
    mean_count[low] <- exp(runif(sum(low), log(1.5), log(6)))
    dispersion <- runif(g, 0.07, 0.22)
    mu <- outer(mean_count, library_scale)
    signal <- which(positive)
    if (length(signal)) {
        peak <- runif(length(signal), 0, 24)
        span <- runif(length(signal), 0.9, 1.5)
        fraction <- (outer(-peak, time, "+") %% 24) / 24
        wave <- cos(2 * pi * fraction)
        asymmetric <- strata[signal] == "asymmetric"
        # Peak at 0, slow decline over 80% of the cycle, fast return to peak.
        x <- fraction[asymmetric, , drop = FALSE]
        wave[asymmetric, ] <- ifelse(x < 0.8, 1 - 2 * x / 0.8,
                                     -1 + 2 * (x - 0.8) / 0.2)
        mu[signal, ] <- mu[signal, ] * 2^(span * wave)
    }
    outliers <- which(strata == "outlier")
    pair <- cbind(outliers, sample.int(length(time), length(outliers), replace = TRUE))
    mu[pair] <- 6 * mu[pair]
    counts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / dispersion), nrow = g,
                     dimnames = list(sprintf("g%05d", seq_len(g)), paste0("s", seq_along(time))))
    list(counts = counts, time = time, strata = strata, positive = positive)
}

score <- function(sim, p, q, method, permutations = NA_integer_) {
    keep <- is.finite(p)
    called <- is.finite(q) & q <= 0.05
    rows <- lapply(c("all", unique(sim$strata)), function(s) {
        included <- if (s == "all") rep(TRUE, length(p)) else sim$strata == s
        d <- included & called
        null <- included & !sim$positive
        signal <- included & sim$positive
        fp <- sum(d & null)
        tp <- sum(d & signal)
        floor <- if (is.na(permutations)) NA_real_ else 1 / (permutations + 1)
        data.frame(method, permutations, stratum = s, genes = sum(included),
                   tested = sum(keep & included), positives = sum(signal), calls = sum(d),
                   true_calls = tp, false_calls = fp, fdp = fp / max(1, sum(d)),
                   sensitivity = if (any(signal)) tp / sum(signal) else NA_real_,
                   null_p05 = if (any(null & keep)) mean(p[null & keep] <= 0.05) else NA_real_,
                   min_p = if (any(included & keep)) min(p[included & keep]) else NA_real_,
                   at_permutation_floor = if (is.na(floor)) NA_integer_ else
                       sum(p[included & keep] == floor))
    })
    do.call(rbind, rows)
}

timed <- function(expression) {
    gc(verbose = FALSE)
    elapsed <- system.time(value <- force(expression))[["elapsed"]]
    list(value = value, elapsed = elapsed)
}

results <- times <- list()
record <- function(rows, seed, scenario) {
    data.frame(seed = seed, scenario = scenario, rows, row.names = NULL)
}
for (scenario in c("sparse", "null")) {
    for (i in seq_len(3)) {
        seed <- if (scenario == "sparse") 6300L + i else 7300L + i
        sim <- simulate_bulk(seed, if (scenario == "sparse") 0.01 else 0)
        if (engine != "voom") {
            # Include the practical cost of count normalization in each elapsed time.
            # The expensive run returns harmonic and omnibus outputs together.
            for (b in if (i == 1L) c(0L, 999L, 9999L) else c(0L, 999L)) {
                fit <- timed(detect_rhythms(normalize_counts(sim$counts), sim$time,
                                            period = 24, permutations = b, seed = seed + 200L))
                stopifnot(identical(fit$value$gene, rownames(sim$counts)))
                method <- if (b == 0L) "harmonic" else "omnibus"
                if (b == 0L) {
                    rows <- score(sim, fit$value$p_harmonic, fit$value$q_harmonic, method)
                } else {
                    rows <- score(sim, fit$value$p_omnibus, fit$value$q_omnibus, method, b)
                }
                results[[length(results) + 1L]] <- record(rows, seed, scenario)
                times[[length(times) + 1L]] <- data.frame(seed, scenario, method, permutations = b,
                                                           elapsed_seconds = fit$elapsed)
                message(scenario, ", ", seed, ", ", method, ", B=", b, ": ", fit$elapsed, " s")
            }
        }
        if (engine != "permutation") {
            # Both pipelines test the same input family; default filter is also
            # evaluated as a distinct pipeline and its test denominator is recorded.
            for (filter_low in c(FALSE, TRUE)) {
                fit <- timed(detect_rhythms_voom(sim$counts, sim$time, periods = 24,
                                                  filter_low = filter_low))
                ii <- match(rownames(sim$counts), fit$value$gene)
                method <- if (filter_low) "voom_filtered" else "voom_all"
                rows <- score(sim, fit$value$p_voom[ii], fit$value$q_voom[ii], method)
                results[[length(results) + 1L]] <- record(rows, seed, scenario)
                times[[length(times) + 1L]] <- data.frame(seed, scenario, method,
                                                           permutations = NA_integer_,
                                                           elapsed_seconds = fit$elapsed)
                message(scenario, ", ", seed, ", ", method, ": ", fit$elapsed, " s")
            }
        }
    }
}
detection <- do.call(rbind, results)
timing <- do.call(rbind, times)
for (category in unique(ifelse(startsWith(detection$method, "voom"), "voom", "permutation"))) {
    belongs <- function(x) if (category == "voom") startsWith(x, "voom") else !startsWith(x, "voom")
    write.csv(detection[belongs(detection$method), ],
              file.path(output, paste0(category, ".csv")), row.names = FALSE)
    write.csv(timing[belongs(timing$method), ],
              file.path(output, paste0(category, "-timing.csv")), row.names = FALSE)
}
writeLines(c(R.version.string, R.version$platform,
             vapply(c("limma", "edgeR"), function(x) paste(x, packageVersion(x)), character(1))),
           file.path(output, "versions.txt"))

# Run from the package source root or use the installed PhaseWeave package.
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1L] else "phase-validation-output"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
if (all(file.exists(c("R/phase.R", "R/intervals.R")))) {
    source("R/phase.R")
    source("R/intervals.R")
} else {
    library(PhaseWeave)
}

simulate_panel <- function(seed) {
    set.seed(seed)
    period <- 24
    n_markers <- 20L
    marker_id <- paste0("m", seq_len(n_markers))
    peaks <- setNames(runif(n_markers, 0, period), marker_id)
    amplitude <- runif(n_markers, 0.7, 2.2)
    baseline <- runif(n_markers, 5, 9)
    profile <- function(times, prefix, shift = 0) {
        wave <- cos(2 * pi * outer(peaks + shift, times, "-") / period)
        errors <- matrix(rnorm(length(wave), sd = 0.8), n_markers)
        # Different sources of measurement noise at the specimen level.
        quality <- sample(c(0.7, 2), length(times), TRUE, prob = c(0.8, 0.2))
        y <- baseline + amplitude * wave + sweep(errors, 2, quality, "*")
        dimnames(y) <- list(marker_id, paste0(prefix, seq_along(times)))
        y
    }
    ref_t <- runif(30, 0, period)
    cal_t <- runif(39, 0, period)
    test_t <- runif(60, 0, period)
    ref <- profile(ref_t, "train")
    cal <- profile(cal_t, "cal")
    test <- profile(test_t, "test")
    jittered <- peaks + rnorm(n_markers, sd = 2)
    reduced <- peaks[amplitude <= median(amplitude)]
    # The shifted batch has a systematic 3 h lag of marker transcription
    # relative to the label used for evaluation.
    shifted <- profile(test_t, "shift", shift = 3)
    assess <- function(scenario, markers, targets) {
        fit <- infer_phase_interval(targets, markers, cal, cal_t, reference_expression = ref,
                                    reference_time = ref_t, coverage = 0.9)
        error <- abs((fit$phase - test_t + period / 2) %% period - period / 2)
        inside <- fit$full_circle | error <= fit$width / 2
        data.frame(seed, scenario, sample = seq_along(test_t), phase = test_t,
                   estimate = fit$phase, error, width = fit$width, inside,
                   interval_status = fit$interval_status,
                   n_genes = fit$n_genes)
    }
    rbind(assess("matched", peaks, test),
          assess("marker jitter", jittered, test),
          assess("strongest half removed", reduced, test),
          assess("shifted batch", peaks, shifted))
}
data <- do.call(rbind, lapply(2101:2125, simulate_panel))
by_seed <- do.call(rbind, lapply(split(data, list(data$scenario, data$seed)), function(d) {
    data.frame(scenario = d$scenario[1], seed = d$seed[1], n_test = nrow(d),
               median_error = median(d$error, na.rm = TRUE), coverage = mean(d$inside),
               median_width = median(d$width), full_fraction = mean(d$interval_status == "full_circle"),
               wide_fraction = mean(d$interval_status == "wide"))
}))
summary <- do.call(rbind, lapply(split(data, data$scenario), function(d) {
    data.frame(scenario = d$scenario[1], n_test = nrow(d),
               median_error = median(d$error, na.rm = TRUE), coverage = mean(d$inside),
               median_width = median(d$width), full_fraction = mean(d$interval_status == "full_circle"),
               wide_fraction = mean(d$interval_status == "wide"))
}))
write.csv(by_seed, file.path(output, "per-seed.csv"), row.names = FALSE)
write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE, digits = 3)

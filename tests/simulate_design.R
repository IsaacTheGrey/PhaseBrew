library(PhaseBrew)

if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    times <- rep(c(0, 3.7, 6, 10, 15, 21, 28, 36, 43), each = 3)
    candidates <- list(regular = times,
                       identical = data.frame(collected = times, dropout = 0),
                       lost = data.frame(collected = times, dropout = 1),
                       aliased = rep(0, 27))
    simulate <- function(plans = candidates, n = 3L) {
        simulate_design(plans, periods = c(short = 14, day = 24), n_genes = 60,
                        n_sim = n, time_col = "collected", seed = 97)
    }
    set.seed(11)
    rng <- .Random.seed
    ans <- simulate()
    stopifnot(identical(.Random.seed, rng), identical(class(ans), "phasebrew_simulation"),
              identical(ans$summary$schedule, names(candidates)),
              identical(ans$summary$n_fit, c(3L, 3L, 0L, 0L)),
              all(ans$summary$power[3:4] == 0),
              all(ans$summary$phase_estimable_rate[3:4] == 0),
              all(is.na(ans$summary$phase_error_fraction[3:4])),
              all(ans$runs$status[ans$runs$schedule == "lost"] == "insufficient_specimens"),
              all(ans$runs$status[ans$runs$schedule == "aliased"] == "unidentifiable"),
              all(ans$period_runs$planted == 12),
              all(ans$period_runs$tested[ans$period_runs$schedule == "regular"] == 60))
    clean <- function(result, id) {
        z <- result$runs[result$runs$schedule == id, ]
        z$schedule <- NULL
        rownames(z) <- NULL
        z
    }
    stopifnot(identical(clean(ans, "regular"), clean(ans, "identical")),
              identical(clean(ans, "regular"), clean(simulate(rev(candidates)), "regular")))
    one <- simulate(candidates["regular"], 1L)
    stopifnot(is.na(one$summary$power_mcse), identical(clean(one, "regular"), clean(ans, "regular")[1, ]))
    periods <- ans$by_period
    stopifnot(all.equal(periods$phase_error, periods$phase_error_fraction * periods$period),
              all.equal(ans$summary$power_mcse[1L], sd(clean(ans, "regular")$power) / sqrt(3)))
    null <- simulate_design(list(a = times), n_sim = 1, n_genes = 60, rhythmic_fraction = 0,
                            dispersion = 0, dropout = 0.15, seed = 9)
    stopifnot(is.na(null$summary$power), is.na(null$summary$wrong_clock_rate),
              null$runs$n_observed < null$runs$n_planned, null$runs$planted == 0)
    bad <- try(simulate_design(list(a = data.frame(time = times, dropout = 1.1))), silent = TRUE)
    stopifnot(inherits(bad, "try-error"), identical(.Random.seed, rng))

    # Equivalent candidate plans must share missing specimens and counts
    # even with different row order and several loss rates at one time.
    plan <- data.frame(collected = times, dropout = rep(c(0, .2, .6), length.out = length(times)))
    reordered <- simulate(list(as_collected = plan, reverse_order = plan[nrow(plan):1L, ]))
    stopifnot(identical(clean(reordered, "as_collected"), clean(reordered, "reverse_order")),
              identical(reordered$settings$schedules[[1L]], reordered$settings$schedules[[2L]]))

    summary_plot <- reordered
    summary_plot$summary$schedule[1L] <- "48 specimens across 12 days at four circadian phases"
    grDevices::pdf(NULL, width = 3, height = 3)
    margins <- graphics::par("mar")
    stopifnot(identical(plot(summary_plot), summary_plot), identical(margins, graphics::par("mar")))
    grDevices::dev.off()
}

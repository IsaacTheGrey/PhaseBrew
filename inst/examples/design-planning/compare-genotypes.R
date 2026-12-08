# Edit the assumed phase shift, count dispersion and collection times for your pilot.
library(PhaseBrew)
set.seed(721)
phase_shift <- 4     # hours later in the mutant
dispersion <- 0.15  # negative-binomial variance = mean + dispersion * mean^2
plans <- list(day_window = seq(2, 12, by = 2), full_cycle = seq(2, 22, by = 4))
replicates <- 3L    # independent specimens per genotype and collection time
n_sim <- 40L
stopifnot(is.finite(phase_shift), phase_shift %% 24 != 0)

# Genes 1-30 shift in the mutant, 31-60 keep the same rhythm, 61-150 are flat.
shifted <- 1:30
amplitude <- c(rep(0.9, 60), rep(0, 90))  # log2 peak above baseline
power <- matrix(NA_real_, n_sim, length(plans), dimnames = list(NULL, names(plans)))
for (b in seq_len(n_sim)) {
    wt_peak <- runif(length(amplitude), 0, 24)
    mutant_peak <- wt_peak
    mutant_peak[shifted] <- mutant_peak[shifted] + phase_shift
    for (plan in names(plans)) {
        times <- rep(plans[[plan]], each = replicates)
        group <- rep(c("WT", "mutant"), each = length(times))
        angle <- 2 * pi / 24 * cbind(outer(wt_peak, times, "-"),
                                     outer(mutant_peak, times, "-"))
        means <- 100 * 2^(amplitude * cos(angle))
        counts <- matrix(rnbinom(length(means), mu = means, size = 1 / dispersion),
                         nrow = length(amplitude))
        fit <- compare_rhythms(counts, rep(times, 2), group, reference = "WT")
        called <- is.finite(fit$q_diff) & fit$q_diff <= 0.05
        power[b, plan] <- sum(called & fit$gene %in% as.character(shifted)) / length(shifted)
    }
}
print(data.frame(schedule = names(plans), specimens = 2 * replicates * lengths(plans),
                 power = colMeans(power), mcse = apply(power, 2, sd) / sqrt(n_sim)),
      row.names = FALSE)
gain <- power[, "full_cycle"] - power[, "day_window"]
print(c(power_gain = mean(gain), paired_mcse = sd(gain) / sqrt(n_sim)))

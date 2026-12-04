library(PhaseWeave)

# Independent full-sort oracle for upper-tail ranks and the calibrated minimum.
rank_test <- function(x) rank(-round(x, 12L), ties.method = "max") / length(x)
set.seed(283)
for (n in c(1L, 2L, 13L, 100L)) {
    for (i in seq_len(10L)) {
        x <- matrix(sample.int(n, 3L * n, replace = TRUE), n, 3L)
        if (i <= 2L) x[, i] <- 1
        tails <- matrix(apply(x, 2L, rank_test), n, 3L)
        minimum <- apply(tails, 1L, min)
        observed <- PhaseWeave:::.pw_permutation_pvalues(x[, 1L], x[, 2L], x[, 3L])
        stopifnot(identical(observed, c(tails[1L, 2L], mean(minimum <= minimum[1L]))))
    }
}
t <- c(2.5, 2.5, 3.2, 4.2, 7.1, 13.2, 18.5, 21.3, 25.9, 29.1)
y <- cos(2 * pi * (t - 3) / 24) + 0.01 * log(t)
units <- c(1, 1e158, 1e-170)
fit <- detect_rhythms(outer(units, y), t, permutations = 99L)
stopifnot(all(fit$status == "ok"),
          max(abs(fit$amplitude / units - fit$amplitude[1])) < 1e-12,
          max(abs(fit$phase - fit$phase[1])) < 1e-12,
          max(abs(log(fit$p_harmonic / fit$p_harmonic[1]))) < 1e-10,
          length(unique(fit$p_omnibus)) == 1L)

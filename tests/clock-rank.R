library(PhaseWeave)

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
period <- 29.53
index <- 0:23
set.seed(55)
y <- rbind(noise = rnorm(length(index)), other = rnorm(length(index)))
counts <- matrix(rpois(60L * length(index), 200), 60L)
group <- rep(c("a", "b"), each = 12L)
have_voom <- requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)

# Repeated observations of two phases support only one harmonic direction.
# Test original units, cycles and an off-axis pair across the phase origin.
for (p in c(period, 1)) {
    for (offset in c(0, -0.19)) {
        time <- (index / 2 + offset) * p
        coverage <- check_design(time, p)$coverage
        fit <- detect_rhythms(y, time, p, permutations = 19L)
        stopifnot(coverage$joint_rank_gain == 1L, coverage$status == "insufficient_phase_coverage",
                  all(fit$status == "insufficient_design"), all(is.na(fit$amplitude)),
                  fails(gene_profile(fit_rhythm_profiles(y, time, p), "noise")))
        if (have_voom)
            stopifnot(fails(detect_rhythms_voom(counts, time, p)),
                      fails(compare_rhythms(counts, time, group, p)))
    }
}

# After dropping missing expression the complete rows may lose a direction
# even when the rest of the matrix and the complete schedule are estimable.
four <- index * period / 4
partial <- y
partial["other", index %% 2L == 1L] <- NA_real_
profile <- fit_rhythm_profiles(partial, four, period)
fit <- detect_rhythms(partial, four, period, permutations = 19L)
stopifnot(identical(fit$status, c("ok", "insufficient_design")),
          is.finite(gene_profile(profile, "noise")$components$amplitude),
          fails(gene_profile(profile, "other")))

# The 2nd harmonic pair adds only one coefficient on a quarter-cycle grid.
# Detection must fall back to the same fundamental in decimal and cycle units.
in_cycles <- detect_rhythms(y, index / 4, 1, permutations = 199L)
in_days <- detect_rhythms(y, four, period, permutations = 199L)
stopifnot(isTRUE(all.equal(in_cycles$log_bf, in_days$log_bf, tolerance = 1e-10)),
          identical(in_cycles$p_rank, in_days$p_rank),
          identical(in_cycles$p_omnibus, in_days$p_omnibus))

# Each block contains only one scheduled phase, including a block straddling
# the wrap at zero. With one truly variable block the test is available, and
# the fixed-phase blocks have the same effect as leaving their rows in place.
frac <- index / 4
blocks <- index %% 4L
blocked <- function(time, period, blocks)
    detect_rhythms(y, time, period, blocks = blocks, permutations = 199L)
for (origin in c(0, 0.12345678905)) {
    fixed <- blocked((frac + origin) * 23.8, 23.8, blocks)
    stopifnot(all(fixed$status == "no_exchangeable_times"), all(is.na(fixed$p_omnibus)))
}
different <- blocks
different[2L] <- 0L
singletons <- ifelse(different == 0L, 0L, index + 10L)
mix <- blocked(frac * 23.8, 23.8, different)
only_variable <- blocked(frac * 23.8, 23.8, singletons)
stopifnot(all(mix$status == "ok"), identical(mix$p_rank, only_variable$p_rank),
          identical(mix$p_omnibus, only_variable$p_omnibus))

# Within the only exchangeable block, several rows still represent exactly
# the same phase. Their distinct permutations must remain tied across units.
b <- rep(1:4, each = 6L)
slots <- c(0, 0, 0, 0, 0.25, 0.25, rep(c(0.25, 0.5, 0.75), each = 6L))
for (case in 1:2) {
    set.seed(412)
    n <- c(600L, 15000L)[case]
    x <- matrix(rnorm(24L * n), n, 24L)[c(215L, 1421L)[case], , drop = FALSE]
    t <- index * c(10, 2)[case] + slots
    for (p in c(1, c(29.53, 23.8)[case])) {
        z <- detect_rhythms(x, t * p, p, blocks = b, permutations = 99L)
        stopifnot(z$p_rank == 0.06, z$p_omnibus == 0.06)
    }
}

# Changing the clock origin rotates the harmonic pair. A nearly antipodal
# schedule below numerical resolution must give the same rank for both axes.
two <- index / 2 + rep(c(0, 1e-8, -1e-8), length.out = length(index))
for (origin in c(0, 1/8)) {
    t <- (two + origin) * period
    stopifnot(check_design(t, period)$coverage$joint_rank_gain == 1L,
              all(detect_rhythms(y, t, period, permutations = 0)$status == "insufficient_design"))
}

# At the numerical boundary, diagnostics must agree with the QR implementation
# used by the fitting backends. Nearby periods that retain full rank still fit.
for (delta in c(1e-6, 1e-4)) {
    periods <- c(24, 24 + delta)
    usable <- delta == 1e-4
    design <- check_design(index, periods)
    stopifnot(all(design$coverage$joint_rank_gain == 2L) == usable,
              all(design$coverage$status == if (usable) "near_alias" else "aliased_period"),
              fails(gene_profile(fit_rhythm_profiles(y, index, periods), "noise")) == !usable)
    if (have_voom) {
        if (usable) {
            out <- detect_rhythms_voom(counts, index, periods)
            stopifnot(all(is.finite(out$p_voom)))
        } else stopifnot(fails(detect_rhythms_voom(counts, index, periods)))
    }
}

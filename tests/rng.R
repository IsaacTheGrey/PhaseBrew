library(PhaseWeave)

time <- 0:11
expr <- rbind(gene = cos(2 * pi * time / 12))
detect <- function(seed) detect_rhythms(expr, time, period = 12, permutations = 31, seed = seed)
simulate <- function(...) simulate_design(list(study = time), periods = 12,
                                         n_genes = 20, n_sim = 1, seed = 41, ...)
have_counts <- requireNamespace("edgeR", quietly = TRUE) && requireNamespace("limma", quietly = TRUE)

# Compare actual subsequent normal draws, including after a failure that
# happens inside the simulation once the private seed has been installed.
RNGkind(normal.kind = "Inversion")
set.seed(32)
expected <- rnorm(4)
set.seed(32)
invisible(detect(41))
if (have_counts) {
    invisible(simulate())
    failure <- try(simulate(mean_count = 1e308, amplitude = 1000, rhythmic_fraction = 1),
                   silent = TRUE)
    stopifnot(inherits(failure, "try-error"))
}
stopifnot(identical(rnorm(4), expected))

# Unseeded permutation tests consume the caller's stream. Seeding the
# caller reproducibly selects the same draws.
set.seed(23)
before <- .Random.seed
first <- detect(NULL)
after <- .Random.seed
set.seed(23)
stopifnot(identical(first, detect(NULL)), identical(after, .Random.seed),
          !identical(before, after))

# Box-Muller keeps an extra normal draw outside .Random.seed. The uniform
# generator and its subsequent draws are still preserved.
set.seed(29, normal.kind = "Box-Muller")
invisible(rnorm(1))
expected_uniforms <- runif(4)
set.seed(29, normal.kind = "Box-Muller")
invisible(rnorm(1))
before <- .Random.seed
invisible(detect(41))
if (have_counts) invisible(simulate())
stopifnot(identical(before, .Random.seed), identical(expected_uniforms, runif(4)))

RNGkind(normal.kind = "Inversion")
rm(".Random.seed", envir = .GlobalEnv)
invisible(detect(41))
stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
if (have_counts) {
    invisible(simulate())
    stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
}

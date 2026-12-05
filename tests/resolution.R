library(PhaseWeave)
a <- permutation_resolution(20000, 999, 0.05, 200)
stopifnot(a$first_possible_rank == 400, a$min_permutations == 1999)
stopifnot(is.na(permutation_resolution(20, 2)$first_possible_rank))
stopifnot(permutation_resolution(20, 19, target_rank = 20)$first_possible_rank == 20)
time <- c(0, 5, 7, 12, 18, 23)
set.seed(100)
fit <- suppressMessages(detect_rhythms(matrix(rnorm(60), 10, 6), time, permutations = 9))
stopifnot(is.na(attr(fit, "permutation_resolution")$first_possible_rank))

# The input-family message arrives before any draws; the final calculation
# uses only genes with an omnibus p-value. Capture the stream at each message.
expr <- rbind(matrix(rnorm(12), 2, 6), constant = 1, missing = NA_real_)
messages <- character()
streams <- list()
record <- function(m) {
    messages <<- c(messages, conditionMessage(m))
    streams[[length(streams) + 1L]] <<- .Random.seed
    invokeRestart("muffleMessage")
}
set.seed(648)
before <- .Random.seed
fit <- withCallingHandlers(detect_rhythms(expr, time, permutations = 39L, seed = NULL),
                           message = record)
stopifnot(length(messages) == 2L,
          grepl("floor of 1/40", messages[1L], fixed = TRUE),
          grepl("n = 4), the earliest possible crossing is rank 2", messages[1L], fixed = TRUE),
          identical(before, streams[[1L]]), !identical(before, streams[[2L]]),
          grepl("2 of 4 input genes", messages[2L], fixed = TRUE),
          grepl("earliest possible crossing is rank 1", messages[2L], fixed = TRUE),
          identical(attr(fit, "permutation_resolution"), permutation_resolution(2L, 39L)))

# All rows tested, no testable rows, and parametric-only calls.
messages <- character()
fit <- withCallingHandlers(detect_rhythms(expr[1:2, ], time, permutations = 9L), message = record)
stopifnot(length(messages) == 1L, grepl("no rank can cross", messages, fixed = TRUE))
messages <- character()
fit <- withCallingHandlers(detect_rhythms(expr[3:4, ], time, permutations = 9L), message = record)
stopifnot(length(messages) == 2L, grepl("No input gene", messages[2L], fixed = TRUE),
          is.null(attr(fit, "permutation_resolution")))
messages <- character()
fit <- withCallingHandlers(detect_rhythms(expr, time, permutations = 0L), message = record)
stopifnot(!length(messages), is.null(attr(fit, "permutation_resolution")))

# At the first attainable BH crossing, exactly k genes can be at the floor.
# Base R is the oracle for both inclusive equality and the adjacent cutoffs.
at_floor <- function(n, k, b) {
    p <- c(rep(1 / (b + 1), k), rep(1, n - k))
    stats::p.adjust(p, "BH")[1L]
}
boundary <- permutation_resolution(9, 59, fdr = 0.03, target_rank = 5)
stopifnot(boundary$first_possible_rank == 5, boundary$min_permutations == 59)
for (n in c(1L, 9L, 17L)) {
    for (k in unique(c(1L, ceiling(n / 2), n))) {
        for (b in c(19L, 59L, 99L)) {
            equal <- at_floor(n, k, b)
            for (alpha in equal * c(1 - .Machine$double.eps, 1, 1 + .Machine$double.eps)) {
                if (alpha >= 1) next
                plan <- permutation_resolution(n, b, alpha, k)
                possible <- vapply(seq_len(n), function(j) at_floor(n, j, b) <= alpha, logical(1))
                stopifnot(identical(as.numeric(which(possible)[1L]), plan$first_possible_rank),
                          at_floor(n, k, plan$min_permutations) <= alpha,
                          at_floor(n, k, plan$min_permutations - 1) > alpha)
            }
        }
    }
}
# The budget may exceed the integer range, or every finite R number.
large <- permutation_resolution(1e8, 999, 0.01)
stopifnot(large$min_permutations == 1e10 - 1,
          is.infinite(permutation_resolution(1, 9, fdr = 1e-310)$min_permutations))

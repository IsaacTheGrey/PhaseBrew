library(PhaseWeave)

# Independent libraries at hours 2 and 26, with a different number at each visit.
time <- c(2, 2, 26, 26, 26)
expr <- rbind(up = c(0, 2, 2, 3, 4), down = c(8, 6, 6, 6, 6),
              flat = c(0, 2, 0, 1, 2), few = c(NA, 4, 10, 12, NA),
              absent = rep(NA_real_, 5))
fit <- check_repeated_phase(expr, time, min_replicates = 2L)
s <- fit$summary
f <- fit$features[match(rownames(expr), fit$features$gene), ]
stopifnot(all(c("group", "time_early", "time_late", "n_early", "n_late", "n_features",
                "median_difference", "median_abs_difference", "n_at_threshold",
                "fraction_at_threshold") %in% names(s)),
          all(c("group", "time_early", "time_late", "gene", "n_early", "n_late",
                "mean_early", "mean_late", "difference") %in% names(f)),
          nrow(s) == 1L, s$time_early == 2, s$time_late == 26,
          s$n_early == 2, s$n_late == 3, s$n_features == 3,
          s$median_difference == 0, s$median_abs_difference == 1,
          s$n_at_threshold == 2, s$fraction_at_threshold == 2/3,
          nrow(fit$features) == 5L, identical(f$gene, rownames(expr)),
          all(f$n_early == c(2, 2, 2, 1, 0)), all(f$n_late == c(3, 3, 3, 2, 0)),
          all(f$mean_early[1:3] == c(1, 7, 1)), all(f$mean_late[1:3] == c(3, 6, 1)),
          all(f$difference[1:3] == c(2, -1, 0)), all(is.na(f$difference[4:5])))

relaxed <- check_repeated_phase(expr, time, threshold = 2)$summary
at_zero <- check_repeated_phase(expr, time, threshold = 0)$summary
stopifnot(relaxed$n_features == 4L, relaxed$n_at_threshold == 2L,
          relaxed$fraction_at_threshold == 0.5, relaxed$median_difference == 1,
          relaxed$median_abs_difference == 1.5,
          at_zero$n_at_threshold == 4L, at_zero$fraction_at_threshold == 1)
unusable <- check_repeated_phase(expr, time, min_replicates = 4L)
stopifnot(unusable$summary$n_features == 0L, unusable$summary$n_at_threshold == 0L,
          is.na(unusable$summary$fraction_at_threshold),
          is.na(unusable$summary$median_difference),
          is.na(unusable$summary$median_abs_difference),
          all(is.na(unusable$features$difference)))

# Three successive cycles, one missing cycle and a decimal visit represented
# two ways. Group B has a collection near, but meaningfully off, its next phase.
t <- c(-0.2, -0.1, 0, 0.1, 0.3, 0.1 + 0.2, 0.4, 0.4, 0.2, 0.3, 0.4 + 1e-7)
g <- factor(c(rep("A|B", 8), rep("B", 3)), levels = c("B", "unused", "A|B"))
x <- rbind(increasing = seq_along(t), decreasing = -seq_along(t))
canonical <- function(tab) {
    indices <- if ("gene" %in% names(tab)) order(tab$group, tab$time_early, tab$gene)
               else order(tab$group, tab$time_early)
    tab <- tab[indices, , drop = FALSE]
    rownames(tab) <- NULL
    tab
}
pairs <- check_repeated_phase(x, t, period = 0.1, group = g)
a <- pairs$summary[pairs$summary$group == "A|B", ]
a <- a[order(a$time_early), ]
b <- pairs$summary[pairs$summary$group == "B", ]
stopifnot(nrow(pairs$summary) == 5L, nrow(a) == 4L, nrow(b) == 1L,
          max(abs(a$time_early - c(-0.2, -0.1, 0, 0.3))) < 1e-15,
          max(abs(a$time_late - c(-0.1, 0, 0.1, 0.4))) < 1e-15,
          all(a$n_early == c(1, 1, 1, 2)), all(a$n_late == c(1, 1, 1, 2)),
          all(a$median_abs_difference == c(1, 1, 1, 2)),
          b$time_early == 0.2, b$time_late == 0.3, b$median_abs_difference == 1)
index <- rev(seq_along(t))
reordered <- check_repeated_phase(x[2:1, index], t[index], period = 0.1, group = g[index])
stopifnot(isTRUE(all.equal(canonical(pairs$summary), canonical(reordered$summary))),
          isTRUE(all.equal(canonical(pairs$features), canonical(reordered$features))))

# A large time origin still distinguishes a representable half-cycle from a
# full cycle. Ambiguous near-matches around one period cannot identify a visit.
origin <- 1e15
large <- check_repeated_phase(matrix(1:3, 1L), origin + c(0, 0.125, 0.25), period = 0.25)
stopifnot(nrow(large$summary) == 1L, large$summary$time_early == origin,
          large$summary$time_late - origin == 0.25, large$features$difference == 2)

# Neither replicates at a single elapsed time, two visits separated by two
# periods, nor one-period spacing observed only between groups forms a pair.
for (empty in list(check_repeated_phase(expr, rep(2, 5)),
                   check_repeated_phase(expr, 2 * time),
                   check_repeated_phase(expr, time, group = as.character(time)))) {
    stopifnot(nrow(empty$summary) == 0L, nrow(empty$features) == 0L,
              identical(names(empty$summary), names(fit$summary)),
              identical(names(empty$features), names(fit$features)),
              is.double(empty$summary$median_difference),
              is.character(empty$features$gene), is.numeric(empty$features$n_early))
}

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
bad <- expr
bad[1L, 1L] <- Inf
ambiguous <- c(0, 1 - 7 * .Machine$double.eps, 1 + 7 * .Machine$double.eps)
stopifnot(fails(check_repeated_phase(matrix(1:3, 1L), ambiguous, period = 1)),
          fails(check_repeated_phase(bad, time)),
          fails(check_repeated_phase(expr, time[-1L])),
          fails(check_repeated_phase(expr, replace(time, 1L, NA))),
          fails(check_repeated_phase(expr, time, group = c("a", "b"))),
          fails(check_repeated_phase(expr, time, group = rep(NA_character_, 5))),
          fails(check_repeated_phase(expr, time, period = 0)),
          fails(check_repeated_phase(expr, time, period = c(1, 24))),
          fails(check_repeated_phase(expr, time, threshold = -1)),
          fails(check_repeated_phase(expr, time, threshold = c(0, 1))),
          fails(check_repeated_phase(expr, time, min_replicates = 0)),
          fails(check_repeated_phase(expr, time, min_replicates = 1.5)))

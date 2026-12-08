library(PhaseBrew)
if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    set.seed(97)
    time <- rep(rep(c(0, 3, 7, 10, 14, 17, 20, 23), 3), 2)
    group <- rep(c("wild", "mutant"), each = length(time) / 2)
    n <- length(time)
    counts <- matrix(stats::rpois(160 * n, 550), 160,
                     dimnames = list(paste0("gene", seq_len(160)), NULL))
    peak <- ifelse(group == "wild", 21, 2)
    log_amp <- ifelse(group == "wild", 0.75, 1.25)
    counts[1, ] <- round(1000 * 2^(log_amp * cos(2 * pi * (time - peak) / 24)))
    counts[2, ] <- 0L
    result <- compare_rhythms(counts, time, group)
    stopifnot(nrow(result) == nrow(counts), result$reference[1] == "wild",
              result$status[1] == "ok", result$status[2] == "filtered",
              result$q_diff[1] < 0.001, is.na(result$p_diff[2]),
              abs(result$phase_shift[1] - 5) < 0.2,
              abs(result$amplitude_diff[1] - 0.5) < 0.04,
              result$amplitude_diff_low[1] <= result$amplitude_diff[1],
              result$amplitude_diff_high[1] >= result$amplitude_diff[1],
              result$phase_shift_halfwidth[1] < 1,
              any(result$status[-c(1, 2)] == "phase_unresolved"))

    reversed <- compare_rhythms(counts, time, group, reference = "mutant")
    stopifnot(isTRUE(all.equal(result$p_diff, reversed$p_diff, tolerance = 1e-7)),
              abs(result$phase_shift[1] + reversed$phase_shift[1]) < 1e-7,
              abs(result$amplitude_diff_low[1] + reversed$amplitude_diff_high[1]) < 1e-7)
    alias <- try(compare_rhythms(counts, time, group, covariates = data.frame(group)), silent = TRUE)
    stopifnot(inherits(alias, "try-error"))

    two_phases <- rep(c(0, 12), length.out = n)
    one_sparse_group <- ifelse(group == "wild", two_phases, time)
    for (schedule in list(two_phases, one_sparse_group, two_phases + 2.2)) {
        stopifnot(inherits(try(compare_rhythms(counts, schedule, group), silent = TRUE), "try-error"))
    }
    if (requireNamespace("Matrix", quietly = TRUE)) {
        sparse <- compare_rhythms(Matrix::Matrix(counts, sparse = TRUE), time, group)
        stopifnot(isTRUE(all.equal(result, sparse)))
    }

    # Independent calculation of the first gene's moderated partial F from
    # the reduction in weighted RSS when the group interaction is added.
    angle <- 2 * pi * time / 24
    other <- as.numeric(group != "wild")
    reduced <- cbind(1, other, cos(angle), sin(angle))
    full <- cbind(reduced, cos(angle) * other, sin(angle) * other)
    dge <- edgeR::DGEList(counts)
    keep <- edgeR::filterByExpr(dge, design = full)
    dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
    v <- limma::voom(dge, full, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(v, full))
    wrss <- function(design) {
        residual <- stats::lm.wfit(design, v$E[1, ], v$weights[1, ])$residuals
        sum(v$weights[1, ] * residual^2)
    }
    expected <- (wrss(reduced) - wrss(full)) / (2 * fit$s2.post[1])
    stopifnot(abs(result$F[1] / expected - 1) < 1e-7)

    if (requireNamespace("statmod", quietly = TRUE)) {
        donor <- rep(seq_len(n / 2), 2)
        offsets <- matrix(rnorm(nrow(counts) * max(donor), sd = 0.12), nrow(counts))
        paired_counts <- round(counts * exp(offsets[, donor]))
        paired <- compare_rhythms(paired_counts, time, group, donor = donor)
        stopifnot(paired$status[1] == "ok", paired$q_diff[1] < 0.001,
                  abs(paired$phase_shift[1] - 5) < 0.5)
        # Independently whiten by Cholesky of the complete covariance, including
        # observation-specific weights on both sides of the donor correlation.
        dge <- edgeR::DGEList(paired_counts)
        dge <- edgeR::calcNormFactors(dge[edgeR::filterByExpr(dge, design = full), , keep.lib.sizes = FALSE])
        v0 <- limma::voom(dge, full, plot = FALSE)
        rho <- limma::duplicateCorrelation(v0, full, block = donor)$consensus.correlation
        v <- limma::voom(dge, full, block = donor, correlation = rho, plot = FALSE)
        fit <- limma::eBayes(limma::lmFit(v, full, block = donor, correlation = rho))
        correlation <- rho * outer(donor, donor, "==")
        diag(correlation) <- 1
        U <- chol(correlation / sqrt(outer(v$weights[1, ], v$weights[1, ])))
        wrss_gls <- function(design) {
            residual <- stats::lm.fit(backsolve(U, design, transpose = TRUE),
                                      backsolve(U, v$E[1, ], transpose = TRUE))$residuals
            sum(residual^2)
        }
        expected <- (wrss_gls(reduced) - wrss_gls(full)) / (2 * fit$s2.post[1])
        stopifnot(rho > 0.4, abs(paired$F[1] / expected - 1) < 1e-6)
    }

    # Constant genes at equal effective depths give zero interaction even
    # when background genes vary and residual variances approach zero.
    set.seed(31)
    times <- runif(12, 0, 96)
    groups <- rep(c("a", "b"), each = 6)
    flat <- outer((1:60) * 10, rep(1, 12))
    set.seed(100)
    background <- outer((1:10) * 15 + 500, rep(1, 12))
    offset <- matrix(sample(-30:30, length(background), replace = TRUE), nrow = 10)
    for (x in list(flat, rbind(flat, background + offset, background - offset))) {
        null <- compare_rhythms(x, times, groups)[seq_len(nrow(flat)), ]
        stopifnot(all(null$F == 0), all(null$p_diff == 1), all(null$q_diff == 1),
                  all(is.na(null$phase_ref)), all(is.na(null$phase_comp)),
                  all(is.na(null$phase_shift)), all(null$phase_shift_halfwidth == 12))
    }

    # The same nonconstant waveform in both groups is also a null
    # interaction. Its individual group amplitudes remain estimable.
    set.seed(31)
    prototype <- matrix(sample(10:900, 180, replace = TRUE), 60, 3)
    phase_index <- rep(1:3, 8)
    groups <- rep(c("a", "b"), each = 12)
    idx <- sample(length(phase_index))
    null <- compare_rhythms(prototype[, phase_index[idx]],
                            c(0, 8, 16)[phase_index[idx]], groups[idx])
    stopifnot(all(null$F == 0), all(null$q_diff == 1), all(null$amplitude_ref > 0))

    # One-count differences on large counts are small but remain well above
    # numerical precision for a deterministic waveform.
    x <- prototype[, phase_index] * 1e6
    changed <- phase_index == 1 & groups == "b"
    x[1, changed] <- x[1, changed] + 1
    x[2, changed] <- x[2, changed] - 1
    tiny <- compare_rhythms(x, c(0, 8, 16)[phase_index], groups)
    stopifnot(all(tiny$q_diff[1:2] < 0.05), all(abs(tiny$amplitude_diff[1:2]) < 1e-8))

    # Even on a nearly antipodal schedule, differences along its well-sampled
    # cosine direction must survive the roundoff check on individual groups.
    t0 <- rep(c(0, 12), 6) + rep(c(-0.00002, 0, 0.00002), 4)
    t <- rep(t0, 2)
    x <- outer((1:120) * 1e9, rep(1, length(t)))
    wave <- round(2 * cos(2 * pi * t / 24))
    x[1, ] <- x[1, ] + wave
    x[2, ] <- x[2, ] - wave
    pair <- compare_rhythms(x, t, rep(c("A", "B"), each = length(t0)))
    stopifnot(all(pair$amplitude_ref[1:2] > 1e-9), all(pair$amplitude_comp[1:2] > 1e-9),
              all(is.finite(pair$phase_ref[1:2])), all(is.na(pair$phase_ref[-(1:2)])))
}

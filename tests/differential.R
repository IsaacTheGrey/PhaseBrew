library(PhaseWeave)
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
}

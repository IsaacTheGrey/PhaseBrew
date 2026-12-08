library(PhaseBrew)
if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    set.seed(827)
    times <- sort(runif(52, 0, 65 * 24))
    times[2L] <- times[1L]
    ps <- c(day = 24, moon = 29.53 * 24)
    batch <- factor(rep(1:2, length.out = length(times)))
    donor <- rep(seq_len(13), each = 4)
    counts <- matrix(rnbinom(52 * 87, mu = 100, size = 40), 87,
                     dimnames = list(paste0("g", 1:87), NULL))
    counts[1L, ] <- round(150 * 2^(1.5 * cos(2 * pi * (times - 3) / ps[1]) +
                                      0.8 * cos(2 * pi * (times - 280) / ps[2])))
    counts[2L, ] <- 0
    result <- detect_rhythms_voom(counts, times, ps, data.frame(batch), filter_low = FALSE)
    keep <- rowSums(counts) > 0
    dge <- edgeR::normLibSizes(edgeR::DGEList(counts[keep, ]))
    design <- cbind(stats::model.matrix(~batch), cos(2 * pi * times / ps[1]),
                    sin(2 * pi * times / ps[1]), cos(2 * pi * times / ps[2]),
                    sin(2 * pi * times / ps[2]))
    v <- limma::voom(dge, design)
    fit <- limma::eBayes(limma::lmFit(v, design))
    # Independently form each gene's WLS coefficient covariance for a
    # two-coefficient Wald test conditional on all other clock and batch terms.
    reference <- function(fit, design, weights, cols, correlation) {
        vapply(seq_len(nrow(weights)), function(g) {
            weighted <- design * sqrt(weights[g, ])
            vcov <- solve(crossprod(weighted, solve(correlation, weighted)))[cols, cols]
            b <- fit$coefficients[g, cols]
            drop(crossprod(b, solve(vcov, b))) / (2 * fit$s2.post[g])
        }, numeric(1L))
    }
    for (i in 1:2) {
        cols <- 2L + 2L * (i - 1L) + 1:2
        ref <- reference(fit, design, v$weights, cols, diag(length(times)))
        rows <- result$period == ps[i] & result$status == "ok"
        prob <- stats::pf(ref, 2, fit$df.total, lower.tail = FALSE)
        stopifnot(isTRUE(all.equal(result$F[rows], ref, tolerance = 1e-9)),
                  isTRUE(all.equal(result$p_voom[rows], prob, tolerance = 1e-9)))
    }
    hits <- result[result$gene == "g1", ]
    stopifnot(abs(hits$phase[1L] - 3) < 1, abs(hits$phase[2L] - 280) < 20,
              all(hits$q_voom < 0.05), all(result$status[result$gene == "g2"] == "filtered"),
              isTRUE(all.equal(result$q_voom, p.adjust(result$p_voom, "BH"))))
    expect_error <- function(x) inherits(try(force(x), silent = TRUE), "try-error")
    stopifnot(expect_error(detect_rhythms_voom(counts, times, c(24, 24))),
              expect_error(detect_rhythms_voom(counts, rep(c(3, 15), 26))),
              expect_error(detect_rhythms_voom(counts, rep(c(0, 12), 26))),
              expect_error(detect_rhythms_voom(counts, times,
                                               covariates = data.frame(alias = cos(2*pi*times/24)))),
              expect_error(detect_rhythms_voom(counts + 0.2, times)))
    # A constant expression panel can exhibit apparent rhythms from the ratio
    # of two round-off errors when posterior residual variances approach zero.
    set.seed(4)
    flat <- detect_rhythms_voom(outer((1:60) * 10, rep(1, 12)), runif(12, 0, 24),
                                filter_low = FALSE)
    stopifnot(all(flat$F == 0), all(flat$p_voom == 1), all(is.na(flat$phase)))
    # Clustered collections amplify coefficient roundoff even for an exactly
    # constant assay. Its reduced-model RSS remains at numerical precision.
    set.seed(145)
    t <- 4 * sort(runif(18))
    constants <- outer((1:120) * 5, rep(1, length(t)))
    flat <- detect_rhythms_voom(constants, t, filter_low = FALSE)
    stopifnot(all(flat$F == 0), all(flat$q_voom == 1), all(is.na(flat$phase)))
    # A genuine, one-count deterministic rhythm remains detectable.
    t <- rep(c(0, 8, 16), 6)
    tiny <- constants * 1e6
    tiny[1, ] <- tiny[1, ] + (t == 0)
    tiny[2, ] <- tiny[2, ] - (t == 0)
    weak <- detect_rhythms_voom(tiny, t, filter_low = FALSE)
    stopifnot(all(weak$q_voom[1:2] < 0.05), all(is.finite(weak$phase[1:2])))
    if (requireNamespace("statmod", quietly = TRUE)) {
        # Coincident observations from each subject share stable gene-specific offsets.
        offsets <- matrix(rnorm(nrow(counts) * 13, sd = 0.5), nrow(counts))
        repeated <- round(counts * exp(offsets[, donor]))
        blockfit <- detect_rhythms_voom(repeated, times, donor = donor, filter_low = FALSE)
        rho <- attr(blockfit, "donor_correlation")
        stopifnot(rho > 0.1)
        repeated_dge <- edgeR::normLibSizes(edgeR::DGEList(repeated[keep, ]))
        d <- design[, c(1L, 3L, 4L)]
        v <- limma::voom(repeated_dge, d, block = donor, correlation = rho)
        f <- limma::eBayes(limma::lmFit(v, d, block = donor, correlation = rho))
        corr <- outer(donor, donor, "==") * rho
        diag(corr) <- 1
        ref <- reference(f, d, v$weights, 2:3, corr)
        stopifnot(isTRUE(all.equal(blockfit$F[keep], ref, tolerance = 1e-8)))
    }
}

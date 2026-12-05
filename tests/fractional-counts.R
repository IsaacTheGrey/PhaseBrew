library(PhaseWeave)

if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    set.seed(91)
    time <- rep(seq(0, 20, by = 4), 4)
    group <- rep(c("control", "mutant"), each = 12)
    whole <- matrix(rpois(40 * length(time), 35), nrow = 40,
                    dimnames = list(paste0("g", 1:40), paste0("s", seq_along(time))))
    counts <- whole + matrix(sample(0:3, length(whole), replace = TRUE) / 4, nrow = 40)
    # Rounding would erase the last gene entirely.
    counts[40, ] <- rep(c(0.125, 0.375), length.out = length(time))
    detector <- function(x, ...) detect_rhythms_voom(x, time, filter_low = FALSE, ...)
    comparison <- function(x, ...) compare_rhythms(x, time, group, filter_low = FALSE, ...)
    profile <- function(x, ...) fit_rhythm_profiles(x, time, method = "voom", filter_low = FALSE, ...)
    fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

    for (fn in list(detector, comparison, profile)) {
        stopifnot(identical(fn(whole), fn(whole, allow_fractional = TRUE)),
                  fails(fn(counts)), fails(fn(counts, allow_fractional = FALSE)))
        for (flag in list(NA, 1, "TRUE", c(TRUE, FALSE), matrix(TRUE))) {
            stopifnot(fails(fn(counts, allow_fractional = flag)))
        }
    }
    for (invalid in c(-0.2, Inf, NaN)) {
        bad <- counts
        bad[1, 1] <- invalid
        stopifnot(fails(detector(bad, allow_fractional = TRUE)))
    }
    empty <- counts
    empty[, 1] <- 0
    stopifnot(fails(detector(empty, allow_fractional = TRUE)),
              fails(fit_rhythm_profiles(log1p(counts), time, allow_fractional = TRUE)))

    detected <- detector(counts, allow_fractional = TRUE)
    changed <- comparison(counts, allow_fractional = TRUE)
    profiles <- profile(counts, allow_fractional = TRUE)
    stopifnot(all(is.finite(detected$p_voom)), all(is.finite(changed$p_diff)))
    if (requireNamespace("Matrix", quietly = TRUE)) {
        sparse <- Matrix::Matrix(counts, sparse = TRUE)
        stopifnot(identical(detected, detector(sparse, allow_fractional = TRUE)))
    }

    # Fit gene-specific weighted regressions directly to fractional-count voom
    # output. Test the full model against its reduced model at fixed weights.
    dge <- edgeR::normLibSizes(edgeR::DGEList(counts))
    angle <- 2 * pi * time / 24
    base_design <- cbind(intercept = 1, cos = cos(angle), sin = sin(angle))
    mutant <- as.numeric(group == "mutant")
    shared <- cbind(base_design, mutant)
    interaction <- cbind(shared, mutant * cos(angle), mutant * sin(angle))
    reference_F <- function(full, reduced) {
        v <- limma::voom(dge, full, plot = FALSE)
        fit <- limma::eBayes(limma::lmFit(v, full))
        vapply(seq_len(nrow(counts)), function(i) {
            rss <- function(design) {
                residuals <- stats::lm.wfit(design, v$E[i, ], v$weights[i, ])$residuals
                sum(v$weights[i, ] * residuals^2)
            }
            (rss(reduced) - rss(full)) / (2 * fit$s2.post[i])
        }, numeric(1L))
    }
    stopifnot(isTRUE(all.equal(detected$F, reference_F(base_design, base_design[, 1, drop = FALSE]),
                               tolerance = 1e-8)),
              isTRUE(all.equal(changed$F, reference_F(interaction, shared), tolerance = 1e-8)))
    gene <- gene_profile(profiles, "g40")
    stopifnot(isTRUE(all.equal(gene$components$amplitude, detected$amplitude[40])),
              isTRUE(all.equal(gene$samples$observed,
                               unname(limma::voom(dge, base_design, plot = FALSE)$E[40, ]))))
}

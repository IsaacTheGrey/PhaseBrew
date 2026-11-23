library(PhaseWeave)
set.seed(44)
t <- c(0, 0, sort(runif(34, 1, 100)), 101, 101)
batch <- data.frame(batch = rep(c(-1, 1), length.out = length(t)))
wave1 <- 1.4 * cos(2*pi*(t-3)/24)
wave2 <- 0.8 * cos(2*pi*(t-35)/67)
y <- 5 + 0.3 * batch$batch + wave1 + wave2
expr <- rbind(g = y, missing = y, absent = NA_real_)
expr["missing", c(1, length(t))] <- NA_real_
colnames(expr) <- paste0("s", seq_along(t))
fit <- fit_rhythm_profiles(expr, t, c(24, 67), covariates = batch)
g <- gene_profile(fit, "g", 24)
g2 <- gene_profile(fit, "missing", 67)
stopifnot(nrow(g$samples) == ncol(expr), identical(g$samples$sample_id, colnames(expr)),
          isTRUE(all.equal(g$samples$observed, unname(y))),
          max(abs(g$samples$elapsed_value - (5 + wave1 + wave2))) < 1e-9,
          max(abs(g$samples$phase_value - (5 + wave1))) < 1e-9,
          max(abs(g$components$amplitude - c(1.4, 0.8))) < 1e-9,
          max(abs(g$components$peak - c(3, 35))) < 1e-9,
          identical(g2$elapsed_curve$time, g$elapsed_curve$time),
          g2$metadata$n_missing == 2, length(unique(g2$samples$sample_id)) == length(t),
          g$phase_curve$value[1L] == tail(g$phase_curve$value, 1L))
bad <- function(code) inherits(try(code, silent = TRUE), "try-error")
stopifnot(bad(gene_profile(fit, "not-a-gene")), bad(gene_profile(fit, "absent")),
          bad(gene_profile(fit, "g", 12)),
          bad(gene_profile(fit_rhythm_profiles(expr, rep(0, length(t))), "g")))
# Exact replicate coordinates are preserved in the table and separated only on display.
positions <- PhaseWeave:::.pw_plot_positions(c(0, 0, 2, 12, 12), c(0, 12))
stopifnot(all(diff(positions) > 0), positions[1L] == 0, positions[5L] == 12)
grDevices::pdf(NULL)
plot(g, time_unit = "hours")
plot(g2, view = "phase", label_samples = TRUE)
grDevices::dev.off()

if (requireNamespace("limma", quietly = TRUE) && requireNamespace("edgeR", quietly = TRUE)) {
    counts <- matrix(rnbinom(100 * length(t), mu = 75, size = 8), 100)
    counts[1L, ] <- rpois(length(t), 30 * 2^(wave1 + wave2))
    counts[100L, ] <- 0
    rownames(counts) <- paste0("g",seq_len(100L))
    donors <- list(NULL)
    if (requireNamespace("statmod", quietly = TRUE)) donors <- c(donors, list(rep(1:19, each=2)))
    for (donor in donors) {
        cached <- fit_rhythm_profiles(counts, t, c(24, 67), "voom", batch, donor, FALSE)
        target <- gene_profile(cached, "g1")
        det <- detect_rhythms_voom(counts, t, c(24, 67), batch, donor, FALSE)
        det <- det[det$gene == "g1", ]
        stopifnot(max(abs(det$amplitude - target$components$amplitude)) < 1e-10,
                  max(abs(det$phase - target$components$peak)) < 1e-10,
                  all(target$samples$weight > 0), bad(gene_profile(cached, "g100")))
    }
    if (requireNamespace("Matrix", quietly = TRUE)) {
        sparse <- fit_rhythm_profiles(Matrix::Matrix(counts, sparse=TRUE), t, c(24, 67),
                                      "voom", batch, filter_low = FALSE)
        dense <- fit_rhythm_profiles(counts, t, c(24, 67), "voom", batch, filter_low = FALSE)
        stopifnot(isTRUE(all.equal(gene_profile(sparse, "g1"), gene_profile(dense, "g1"))))
    }
}

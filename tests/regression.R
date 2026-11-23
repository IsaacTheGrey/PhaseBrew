library(PhaseWeave)

# Replicates, off-grid times and gene-specific missing values share one matrix.
t <- c(0, 0, 3.5, 7, 7, 12, 16, 20, 24, 27.5, 32, 37, 43, 48)
p <- 29.5
x <- rbind(marker = 7 + 2 * cos(2 * pi * (t - 4) / p), flat = 1, missing = NA_real_)
x[1, 6] <- NA
set.seed(409)
rng <- .Random.seed
fit <- detect_rhythms(x, t, period = p, permutations = 99)
stopifnot(identical(.Random.seed, rng), abs(fit$phase[1] - 4) < 1e-8,
          abs(fit$amplitude[1] - 2) < 1e-8, fit$n[1] == length(t) - 1,
          fit$p_omnibus[1] >= 1/100,
          identical(fit$status, c("ok", "constant_after_adjustment", "insufficient_design")))
blocked <- detect_rhythms(x, t, period = p, blocks = seq_along(t), permutations = 5)
stopifnot(blocked$status[1] == "no_exchangeable_times", is.na(blocked$p_omnibus[1]))

# Reversed metadata and an absent sample-by-type group.
counts <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), 2, dimnames = list(c("g1", "g2"), letters[1:4]))
meta <- data.frame(sample_id = c("A","A","B","B"), time = 0, type = c("X","X","X","Y"),
                   row.names = letters[1:4])
pb <- pseudobulk_counts(counts, meta[4:1, ], cell_type_col = "type")
stopifnot(identical(pb$samples$n_cells, c(2L, 1L, 1L)),
          all(pb$counts[, 1] == c(4, 6)),
          identical(dim(normalize_counts(pb$counts)), c(2L, 3L)))
if (requireNamespace("Matrix", quietly = TRUE)) {
    sparse <- pseudobulk_counts(Matrix::Matrix(counts, sparse = TRUE), meta, cell_type_col = "type")
    stopifnot(isTRUE(all.equal(as.matrix(sparse$counts), pb$counts)))
}

# Known marker peaks straddle time zero. Predict each target independently.
peak <- c(a = 0, b = 6, c = 12, d = 18)
wave <- function(t) 5 + cos(2 * pi * outer(peak, t, "-") / 24)
target <- wave(c(23, 1))
pred <- infer_phase(target, peak, reference_expression = wave(t), reference_time = t)
stopifnot(all(pred$status == "ok"), max(abs(pred$phase - c(23, 1))) < 1e-8)

library(PhaseBrew)

peaks <- c(a = 0, b = 5, c = 10, d = 17, e = 21)
times <- seq(0, 21, by = 3)
ref <- 2 + cos(2 * pi * outer(peaks, times, "-") / 24)
colnames(ref) <- names(times) <- paste0("worm", seq_along(times))
# Genes with a missing reference value, silence throughout the reference,
# or absent from the reference cannot satisfy the detection threshold.
ref <- rbind(ref, missing = c(NA_real_, rep(1, 7)), silent = 0)
panel <- c(rownames(ref), "unmatched")
counts <- cbind(cell_z = c(0, 0, 0, 0, 0, 0, 0, 0, 0),
                cell_b = c(0, 3, 0, 1, 0, 1, 1, 1, 2500),
                cell_a = c(3, 2, 0, 2, 1, 1, 1, 1, 1000),
                cell_c = c(0, 1, 6, 2, 0, 0, 0, 0, 15000))
rownames(counts) <- c(panel, "background")
fit <- infer_cell_phase(counts, panel, ref, rev(times))
stopifnot(identical(fit$cell, colnames(counts)),
          identical(fit$n_detected, c(0L, 2L, 4L, 3L)),
          identical(fit$status, c("too_few_detected", "too_few_detected", "ok", "ok")),
          all(is.na(fit$phase[1:2])))
keepers <- counts[, 3:4, drop = FALSE]
y <- log1p(1e4 * sweep(keepers[names(peaks), ], 2, colSums(keepers), "/"))
expected <- infer_phase(y, names(peaks), reference_expression = ref, reference_time = times,
                        method = "within_specimen")
stopifnot(identical(fit$phase[3:4], expected$phase),
          identical(infer_cell_phase(counts, panel, ref, times, min_detected = 4)$status,
                    c("too_few_detected", "too_few_detected", "ok", "too_few_detected")),
          all(infer_cell_phase(counts, "unknown", ref, times)$status == "too_few_detected"),
          all(infer_cell_phase(counts[, 3:4], panel, ref, rep(0, length(times)))$status ==
              "poor_reference_coverage"))
invalid <- function(x) inherits(try(x, silent = TRUE), "try-error")
stopifnot(invalid(infer_cell_phase(counts + 0.1, panel, ref, times)),
          invalid(infer_cell_phase(counts, panel, -ref, times)),
          invalid(infer_cell_phase(counts, panel, ref, times, min_detected = 2)),
          invalid(infer_cell_phase(counts[, 1, drop = FALSE], panel, ref, 0)),
          invalid(infer_cell_phase(counts, panel, ref, times, period = 0)))
if (requireNamespace("Matrix", quietly = TRUE)) {
    sc <- Matrix::Matrix(counts, sparse = TRUE)
    sr <- Matrix::Matrix(ref, sparse = TRUE)
    stopifnot(identical(infer_cell_phase(sc, panel, sr, times), fit),
              all(infer_cell_phase(sc, "unknown", sr, times)$n_detected == 0L))
}

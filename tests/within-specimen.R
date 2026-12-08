library(PhaseBrew)

period <- 30
peaks <- setNames(rep((0:3) * period / 4, 2), letters[1:8])
markers <- names(peaks)
wave <- function(t, prefix) {
    x <- 8 + cos(2 * pi * outer(peaks, t, "-") / period)
    colnames(x) <- paste0(prefix, seq_along(t))
    x
}
reference_time <- c(0, 0, 3.7, 9.2, 14, 18.5, 25, 28.1)
reference <- wave(reference_time, "ref")
names(reference_time) <- colnames(reference)
truth <- c(29.8, 0.3, 10.2)
target <- wave(truth, "target")
predict_within <- function(x, panel = markers, ref = reference,
                           time = reference_time, ...) {
    infer_phase(x, panel, period, reference_expression = ref, reference_time = time,
                method = "within_specimen", ...)
}
equal <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-8))
invalid <- function(x) inherits(try(x, silent = TRUE), "try-error")

# The time origin is learned from timed profiles. Named numeric peaks and a
# vector of marker IDs specify the same panel even when their order differs.
fit <- predict_within(target)
stopifnot(all(fit$status == "ok"), all(fit$n_genes == 8L), equal(fit$phase, truth),
          equal(predict_within(target, rev(peaks + 7))$phase, truth),
          equal(predict_within(target, time = rev(reference_time))$phase, truth))
legacy <- infer_phase(target, peaks, period, reference, reference_time)
stopifnot(identical(legacy, infer_phase(target, peaks, period, reference,
                                        reference_time, method = "calibrated")))

# Each reference and target specimen can have its own positive scale and
# shift. Unrelated targets and changes in gene order leave predictions intact.
affine <- function(x, scale, shift) sweep(sweep(x, 2L, scale, "*"), 2L, shift, "+")
r <- affine(reference, c(0.1, 5, 2, 0.3, 4, 0.25, 6, 0.75), seq(10, 80, 10))
q <- affine(target, c(7, 0.1, 3), c(-80, 12, 57))
q <- q[rev(markers), , drop = FALSE]
stopifnot(equal(predict_within(q, ref = r)$phase, truth),
          equal(predict_within(q[, 1L], ref = r)$phase, truth[1L]),
          equal(predict_within(q[, c(3, 1, 2)], ref = r)$phase, truth[c(3, 1, 2)]))

# A missing or zero-weight marker must be absent from BOTH the target's
# normalization and the fitted reference profiles for that target.
incomplete <- q
incomplete["b", 1L] <- NA
subset_fit <- predict_within(q, panel = setdiff(markers, "b"))
mixed <- predict_within(incomplete)
w <- setNames(rep(1, length(markers)), markers)
w["b"] <- 0
stopifnot(identical(mixed$n_genes, c(7L, 8L, 8L)),
          equal(mixed$phase[1L], subset_fit$phase[1L]),
          equal(mixed$phase[-1L], truth[-1L]),
          equal(predict_within(q, weights = w)$phase, subset_fit$phase))
r_missing <- reference
r_missing["b", 1L] <- NA
ref_fit <- predict_within(q, ref = r_missing)
stopifnot(all(ref_fit$n_genes == 7L), equal(ref_fit$phase, subset_fit$phase))
r_constant <- reference
r_constant[, 1L] <- 70
stopifnot(equal(predict_within(q, ref = r_constant)$phase, truth))

# Giving a marker double weight matches adding a second copy of that marker
# to the panel, including for a target that departs from its training pattern.
w["b"] <- 2
altered <- target
altered["b", ] <- altered["b", ] + 1
copies <- predict_within(rbind(altered, duplicate = altered["b", ]),
                         panel = c(markers, "duplicate"),
                         ref = rbind(reference, duplicate = reference["b", ]))
weighted <- predict_within(altered, weights = w)
stopifnot(equal(copies$phase, weighted$phase),
          any(abs(weighted$phase - predict_within(altered)$phase) > 1e-3))

# Distinguish an unusable specimen, poor reference-time coverage, and a
# reference profile with no estimable pair of rhythmic directions.
bad <- target
bad[-(1:2), 1] <- NA
bad[, 2] <- 5
rejected <- predict_within(bad)
static <- reference
static[] <- rep(seq_len(nrow(static)), ncol(static))
stopifnot(identical(rejected$status, c("too_few_genes", "no_phase_signal", "ok")),
          all(is.na(rejected$phase[1:2])), equal(rejected$phase[3], truth[3]),
          all(predict_within(target, time = rep(c(0, period/2), 4))$status ==
              "poor_reference_coverage"),
          all(predict_within(target, ref = static)$status == "poor_phase_coverage"),
          invalid(predict_within(target, min_genes = 2L)),
          invalid(predict_within(target, panel = c(markers, markers[1L]))),
          invalid(infer_phase(target, peaks, baseline = w, amplitude = w,
                              method = "within_specimen")))

# Calibration and target preprocessing must use the same point predictor.
# Give calibration specimens a one-hour labeling offset to create a
# non-zero interval that wraps around the period boundary.
cal_time <- (0:14) * 2
cal <- wave(cal_time + 1, "cal")
names(cal_time) <- colnames(cal)
interval <- function(q, cal, ...) {
    infer_phase_interval(q, markers, cal, rev(cal_time), period, reference,
                         reference_time, method = "within_specimen", ...)
}
arcs <- interval(q, affine(cal, seq(0.2, 3, 0.2), seq_along(cal_time)))
stopifnot(equal(arcs$phase, truth), all(arcs$n_calibration == length(cal_time)),
          equal(arcs$width, rep(2, ncol(q))), arcs$wraps[1L], !arcs$wraps[3L])
old_arcs <- infer_phase_interval(target, peaks, cal, cal_time, period,
                                 reference, reference_time)
stopifnot(identical(old_arcs, infer_phase_interval(target, peaks, cal, cal_time,
          period, reference, reference_time, method = "calibrated")))
overlap <- target
colnames(overlap)[1L] <- colnames(cal)[3L]
stopifnot(invalid(interval(overlap, cal)))

if (requireNamespace("Matrix", quietly = TRUE)) {
    # Sparse assays preserve true zeros, explicit NA and barcode order.
    # One nonzero marker can give a computable phase without a detection gate.
    sparse <- function(x) Matrix::Matrix(x, sparse = TRUE)
    cells <- cbind(one_detected = c(1, rep(0, 7)), absent = rep(0, 8),
                   observed = target[, 1L], incomplete = target[, 2L])
    rownames(cells) <- markers
    cells["b", "incomplete"] <- NA_real_
    sparse_fit <- predict_within(sparse(cells), ref = sparse(reference))
    stopifnot(identical(sparse_fit, predict_within(cells)),
              identical(sparse_fit$status[1:2], c("ok", "no_phase_signal")),
              identical(sparse_fit$n_genes, c(8L, 8L, 8L, 7L)),
              identical(interval(sparse(cells), sparse(cal)), interval(cells, cal)),
              identical(infer_phase(sparse(cells), peaks, period, sparse(reference),
                                    reference_time),
                        infer_phase(cells, peaks, period, reference, reference_time)))
    broken <- sparse(cells)
    broken[1L, 1L] <- Inf
    stopifnot(invalid(predict_within(broken)))
}

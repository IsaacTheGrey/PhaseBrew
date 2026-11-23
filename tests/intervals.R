library(PhaseWeave)
peaks <- c(a = 0, b = 6, c = 12, d = 18)
mu <- setNames(rep(5, 4), names(peaks))
amp <- setNames(rep(1, 4), names(peaks))
profile <- function(t) 5 + cos(2 * pi * outer(peaks, t, "-") / 24)
cal_t <- c(21, 6, 0, 0, 3, 11, 13, 19, 17, 22)
cal <- profile(cal_t + 2)
colnames(cal) <- names(cal_t) <- paste0("c", seq_along(cal_t))
x <- profile(c(23.5, 5))
pred <- infer_phase_interval(x, peaks, cal, rev(cal_t), baseline = mu, amplitude = amp)
stopifnot(max(abs(pred$width - 4)) < 1e-8, identical(pred$wraps, c(TRUE, FALSE)),
          abs(pred$lower[1] - 21.5) < 1e-8, abs(pred$upper[1] - 1.5) < 1e-8)
small <- infer_phase_interval(x, peaks, cal[, 1:5], cal_t[1:5], baseline = mu, amplitude = amp)
stopifnot(all(small$full_circle), all(small$width == 24), all(!small$wraps))
x[, 2] <- NA_real_
mid <- infer_phase_interval(x, peaks, cal, cal_t, baseline = mu, amplitude = amp, max_width = 3)
stopifnot(identical(mid$interval_status, c("wide", "full_circle")),
          is.na(mid$phase[2]), mid$width[2] == 24)
cal0 <- cal
cal0[,] <- NA_real_
none <- infer_phase_interval(x, peaks, cal0, cal_t, baseline = mu, amplitude = amp)
stopifnot(all(none$full_circle), all(none$n_calibration == 0))
overlap <- x
colnames(overlap) <- colnames(cal)[1:2]
stopifnot(inherits(try(infer_phase_interval(overlap, peaks, cal, cal_t,
                     baseline = mu, amplitude = amp), silent = TRUE), "try-error"))

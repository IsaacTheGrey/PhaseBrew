\name{infer_phase_interval}
\alias{infer_phase_interval}
\title{Predict sample phase with a calibrated circular prediction interval}
\usage{
infer_phase_interval(expression, gene_phases, calibration_expression,
    calibration_time, period = 24, reference_expression = NULL,
    reference_time = NULL, baseline = NULL, amplitude = NULL,
    weights = NULL, min_genes = 3L, coverage = 0.9,
    max_width = period / 2, method = c("calibrated", "within_specimen"))
}
\arguments{
\item{expression}{Normalized expression, markers in rows, unknown specimens
in columns, or a named numeric vector for a single specimen. Numeric sparse
matrices from \pkg{Matrix} are supported.}
\item{gene_phases}{Named numeric vector of expected peak times. The
within-specimen method also accepts a character vector of marker IDs.}
\item{calibration_expression}{Normalized expression of independent specimens with
known phase. Markers, expression preprocessing and model choices must have been
fixed before inspecting these specimens.}
\item{calibration_time}{Finite known phases, in column order or named by
calibration column ID, sharing the marker phase origin and time units.}
\item{period}{Positive cycle length in the units of the supplied phases.}
\item{reference_expression,reference_time}{Independent timed training specimens
for estimating marker levels and amplitudes or training the within-specimen
predictor. Use disjoint biological
units for training, interval calibration and evaluation.}
\item{baseline,amplitude}{For the calibrated method, alternatively supply named marker levels and positive
amplitudes previously estimated outside the calibration and target sets.}
\item{weights,min_genes}{Marker weights and minimum usable marker count passed
to \code{\link{infer_phase}}.}
\item{coverage}{Desired marginal prediction coverage, strictly between zero and one.}
\item{max_width}{Flag intervals at least this wide, in time units. Defaults to
half the period. This flag does not alter the fitted interval.}
\item{method}{Point prediction method from \code{\link{infer_phase}}.
The same method is used to score every calibration and target specimen.}
}
\description{
Returns a point estimate and split conformal prediction arc for each unknown
specimen. Use labeled calibration specimens held out from all fitting and
marker selection. Use expression preprocessing appropriate for the selected
point predictor. Specimen IDs must be distinct wherever provided.
}
\details{
For each estimable calibration specimen, the shortest circular error in
fractions of a cycle is divided by a positive difficulty score. The score is
the larger of 0.01 and atan2(residual RMSE times design condition number,
fitted signal times square root of the usable marker count) divided by two
pi. The score is 0.25 when the point fit exhausts the marker degrees of
freedom: two usable markers in calibrated mode or three after within-specimen
centering. This fixed score scales intervals for
sample quality without assuming a parametric error law.

For n estimable calibration specimens take the order statistic with index
ceiling((n + 1) times coverage). Multiply it by each target's score to obtain
its radius in cycles. A radius of half a cycle covers the entire clock.
The full circle is also returned for a target with no point prediction, or
when the index exceeds n. For example, 90 percent coverage requires at least
nine estimable calibration specimens for a potentially informative interval.

The finite-sample marginal coverage statement assumes a fixed point model
and exchangeability of the labeled calibration and future specimens, including
their phase distribution, marker measurements, and preprocessing. The
calibration quantile is taken within specimens passing the fixed point-fit
criteria. Unestimable specimens receive the full circle. Coverage is marginal
over calibration and future data. It can differ by phase, batch, donor
subgroup or interval width. Wide intervals flag low precision. Selective
reporting of narrow intervals, domain shifts and pooling dependent samples
require separate validation. Supply one independent biological specimen per
column. Disjoint column IDs help detect accidental reuse but do not establish
biological independence. Multiple cell barcodes from one animal share a
biological unit. Counting each barcode as an independent calibration specimen
can invalidate the reported coverage.
}
\value{
A data frame containing all \code{\link{infer_phase}} columns plus inclusive
arc endpoints \code{lower} and \code{upper}, \code{width} in time units,
\code{wraps} (arc crosses zero), \code{full_circle}, nominal \code{coverage},
\code{n_calibration} (estimable calibration specimens), and
\code{interval_status} (\code{ok}, \code{wide}, or \code{full_circle}).
Full circles have endpoints 0, width equal to the period, and include every
phase. For a wrapping arc a time belongs if it is at least lower or at most
upper after reduction modulo the period.
}
\references{
Angelopoulos AN and Bates S (2023). Conformal Prediction: A Gentle
Introduction. \doi{10.1561/2200000101}.
}
\examples{
peak <- c(a = 0, b = 6, c = 12, d = 18)
profile <- function(t) 5 + cos(2 * pi * outer(peak, t, "-") / 24)
cal_time <- seq(0, 22, by = 2)
infer_phase_interval(profile(23.8), peak, profile(cal_time), cal_time,
    baseline = setNames(rep(5, 4), names(peak)),
    amplitude = setNames(rep(1, 4), names(peak)))
}

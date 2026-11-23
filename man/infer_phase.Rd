\name{infer_phase}
\alias{infer_phase}
\title{Estimate a sample's phase from markers with known peak times}
\usage{
infer_phase(expression, gene_phases, period = 24,
            reference_expression = NULL, reference_time = NULL,
            baseline = NULL, amplitude = NULL, weights = NULL,
            min_genes = 3L)
}
\arguments{
  \item{expression}{Numeric matrix or numeric data frame with unique gene
  names as row names and unknown samples in columns, or a named numeric
  vector for one sample. Supply normalized expression on the same scale as
  the reference, for example log-normalized bulk or pseudobulk expression.}
  \item{gene_phases}{Named numeric vector of marker peak times, with gene
  identifiers as names. Peaks and sampling times share a time origin.}
  \item{period}{Positive cycle length in the units of the peak times.
  For example, use 24 for a 24-hour cycle or 29.53 for a 29.53-day cycle.}
  \item{reference_expression}{Independent calibration samples in the same
  format as \code{expression}, covering multiple phases. Use matched
  tissue or cell type and compatible normalization. Supply together with
  \code{reference_time}.}
  \item{reference_time}{Numeric sampling times for calibration columns.
  Unnamed times follow column order. Named times are matched to column names.}
  \item{baseline}{Named numeric vector of known mean levels around which
  each marker oscillates. Supply together with \code{amplitude} as an
  alternative to training data.}
  \item{amplitude}{Named numeric vector of known positive peak-to-mean
  amplitudes on the input expression scale. For expression already centered
  and divided by externally estimated amplitudes, supply zeros for
  \code{baseline} and ones for \code{amplitude}.}
  \item{weights}{Optional named nonnegative marker weights. Defaults to equal
  weights after amplitude normalization. Zero or absent weights omit a marker.}
  \item{min_genes}{Minimum usable marker count for a sample. Default 3,
  minimum 2.}
}
\description{
Estimates phase within one cycle for each unknown sample using a marker
panel with independently supplied peak times and calibration. Absolute
expression from a single sample requires gene-specific levels and amplitudes
to compare markers across genes.
}
\details{
For timed calibration data, the function fits a level and amplitude for
each marker by least squares against a cosine with its specified peak.
It excludes markers with fewer than three observed calibration values,
indistinguishable cosine values across observations, or a nonpositive or
numerically negligible estimated amplitude. Times may be repeated or
irregular. Supply independent biological units on columns for calibration.
Prediction uses the same fitted marker levels for every target column.

For each unknown sample, the function subtracts each marker's level and
divides by its amplitude. It regresses these values on the cosine and sine
of the marker peak angles, without an intercept. The angle of the two
coefficients estimates the sample phase. Weights apply on the standardized
expression scale. The model allows a common sample-level scaling of the
rhythmic signal. Results assume that the markers preserve their reference
peak ordering and follow approximately sinusoidal profiles. Calibrate and
evaluate on separate biological units. Missing expression values and
unmatched markers are omitted per sample.
}
\value{
A data frame with one row per input sample and columns
\code{sample}, \code{phase} (time units in the half-open interval from
zero to \code{period}), \code{n_genes} (usable markers),
\code{signal} (length of the fitted coefficient vector),
\code{residual_rmse} (weighted root mean squared residual in standardized
expression units), \code{condition} (largest divided by smallest singular
value of the weighted marker design), and \code{status}.
The function returns a missing phase when \code{status} is
\code{"too_few_genes"}, \code{"poor_phase_coverage"} (condition above
10,000 or singular), or \code{"no_phase_signal"} (numerically negligible
fitted vector). A status of \code{"ok"} indicates a computable phase.
The diagnostics describe fit and marker coverage. They do not quantify
prediction uncertainty.
}
\examples{
peak <- c(A = 0, B = 6, C = 12, D = 18)
training_times <- c(0, 3, 3, 7, 15, 21)
profile <- function(times) {
    outer(peak, times, function(p, t) 5 + 2 * cos(2 * pi * (t - p) / 24))
}
training <- profile(training_times)
unknown <- profile(c(23, 2))
infer_phase(unknown, peak, reference_expression = training,
            reference_time = training_times)
}

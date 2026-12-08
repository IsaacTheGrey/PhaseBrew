\name{infer_phase}
\alias{infer_phase}
\title{Estimate specimen phase from a marker panel}
\usage{
infer_phase(expression, gene_phases, period = 24,
            reference_expression = NULL, reference_time = NULL,
            baseline = NULL, amplitude = NULL, weights = NULL,
            min_genes = 3L, method = c("calibrated", "within_specimen"))
}
\arguments{
  \item{expression}{Numeric matrix or numeric data frame with unique gene
  names as row names and unknown samples in columns, or a named numeric
  vector for one sample. Numeric sparse matrices from \pkg{Matrix} are
  supported. Supply normalized expression, for example log-normalized
  bulk, pseudobulk or single-cell expression. The calibrated method needs compatible
  expression levels in the reference and target.}
  \item{gene_phases}{Named numeric vector of marker peak times, with gene
  identifiers as names. Peaks and sampling times share a time origin.
  For \code{"within_specimen"}, supply a character vector of unique marker IDs
  or a named numeric peak vector. Only the marker identifiers are used.}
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
  alternative to training data for \code{"calibrated"}.}
  \item{amplitude}{Named numeric vector of known positive peak-to-mean
  amplitudes on the input expression scale. For expression already centered
  and divided by externally estimated amplitudes, supply zeros for
  \code{baseline} and ones for \code{amplitude}.}
  \item{weights}{Optional named nonnegative marker weights. Defaults to equal
  weights. Zero or absent weights omit a marker. In within-specimen mode the
  weights apply to both within-column standardization and phase estimation.}
  \item{min_genes}{Minimum usable marker count for a sample. Finite values
  include observed zeros. Defaults to 3.
  The calibrated method permits 2 and the within-specimen method requires at least 3.}
  \item{method}{\code{"calibrated"} uses supplied peak phases and calibrated
  marker levels and amplitudes. \code{"within_specimen"} learns a clock from
  the relative expression of markers in independent timed reference specimens.
  Supply \code{reference_expression} and \code{reference_time} for this method.}
}
\description{
Estimates phase within one cycle for each unknown sample using either calibrated
marker peaks or relative expression patterns learned from timed reference specimens.
}
\details{
With \code{"calibrated"} and timed calibration data, the function fits a level and amplitude for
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

With \code{"within_specimen"}, select the marker panel independently of the
targets. Provide timed reference specimens covering the cycle. For each
target, the model uses markers with finite values throughout the reference
and in that target. It centers and scales each specimen across the same
markers. Reference specimens with constant expression on that subset are
uninformative and omitted. The remaining reference specimens must cover at
least three distinct phases with a well-conditioned time design.
Each marker's standardized trajectory is fitted
to an intercept, cosine and sine of the reference phase. The target's
standardized profile is projected onto the two fitted rhythmic patterns
after subtracting their fitted marker intercepts. The angle of its two
coefficients gives the predicted phase. A single target suffices.

A constant added to every marker in one specimen, or multiplication of all
its markers by the same positive factor, leaves the standardized profile
unchanged. This applies on the supplied expression scale. Gene-specific
assay effects and changes in marker rhythms can affect predictions.
Use independent specimens to validate the predictor on the intended assay.

For single cells with raw UMI counts, use \code{\link{infer_cell_phase}} to
normalize by the whole library and withhold estimates from cells with too few
detected markers. The \code{single-cell-pseudobulk} vignette demonstrates a matched
cell-type reference and evaluation on cells from held-out animals. Collection
time measures agreement with the external schedule. Establishing intrinsic
cell phase also requires independent biological evidence.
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
fitted vector). For within-specimen prediction, \code{"poor_reference_coverage"}
indicates that the usable reference times cannot resolve a well-conditioned
intercept, cosine and sine fit. \code{"poor_phase_coverage"} refers to the
two learned marker patterns. A flat target gives \code{"no_phase_signal"}.
A status of \code{"ok"} indicates a computable phase.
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
infer_phase(2 * unknown + 3, names(peak), reference_expression = training,
            reference_time = training_times, method = "within_specimen")
}

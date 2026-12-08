\name{compare_rhythms}
\alias{compare_rhythms}
\title{Compare expression rhythms against a reference genotype or condition}
\description{
Tests whether each comparison group differs from the reference in its
fundamental harmonic coefficients. Reports the amplitude, peak phase and
changes for each comparison.
}
\usage{
compare_rhythms(counts, time, group, period = 24, reference = NULL,
                covariates = NULL, donor = NULL, filter_low = TRUE,
                level = 0.95, allow_fractional = FALSE)
}
\arguments{
\item{counts}{Matrix of finite nonnegative raw counts, with genes in
rows and bulk specimens or cell-type pseudobulks in columns. The default requires whole numbers. Supply the full
matrix for library normalization and variance estimation.}
\item{time}{Numeric vector of actual collection times in column order. Times
may be irregular or replicated.}
\item{group}{Factor or vector with at least two observed group labels in column order.}
\item{period}{Prespecified positive period in the units of \code{time}.}
\item{reference}{Reference group name. Required with three or more groups.
For two groups it defaults to the first observed factor level, or the first
group encountered for other vector types. All differences are comparison
minus reference.}
\item{covariates}{Optional additive nuisance covariates with rows in count
column order.}
\item{donor}{Optional donor IDs in count column order, for paired or repeated
specimens. Consensus correlation and weights are estimated as described for
\code{\link{detect_rhythms_voom}}.}
\item{filter_low}{Apply edgeR's design-aware expression filter. With FALSE,
drop only genes with zero total counts.}
\item{level}{Confidence level for approximate, within-gene simultaneous
effect bounds, between zero and one.}
\item{allow_fractional}{Set to TRUE for fractional read assignments on the original count scale, such as featureCounts output with \code{--fraction}. The interaction model uses the supplied fractions throughout filtering, TMM normalization and voom fitting. Supply counts before library-size normalization or log transformation.}
}
\details{
Each comparison uses specimens from that group and the reference. Filtering,
TMM factors, voom weights and variance moderation are estimated within each
pair, so the reference estimates can vary between pairs. A single BH adjustment
covers all finite interaction p-values in the call. For a single pair, the
adjustment covers just the genes tested in that pair.

The model allows a separate mean for each group and a group-specific cosine
and sine coefficient pair. The two-degree-of-freedom moderated F statistic
tests equality of the coefficient pairs conditional on nuisance covariates.
An interaction contrast that is zero to numerical precision receives F = 0
and p = 1, including when both groups follow the same nonconstant rhythm.
A shift in mean expression alone is absorbed by the group main effect.
The calculation uses gene-specific voom precision weights and the fitted
donor correlation for coefficient covariance, and limma's moderated
residual variance and denominator degrees of freedom. The tested difference
can involve amplitude, phase, or both. The results require an identifiable
design, residual replication, and at least two retained genes for voom.
An entirely filtered assay yields a table of filtered results.

The four coefficients define an approximate joint confidence ellipsoid per
gene. Each two-coefficient projection is enclosed in a disk centered at the
fitted coefficient pair with radius given by the square root of the largest
eigenvalue of the covariance times four times the requested F quantile
(4 numerator degrees of freedom). The disk gives conservative amplitude and
phase bounds. If the disk reaches the origin, phase spans a full cycle.
The amplitude difference bounds subtract opposite group endpoints. The
phase shift interval combines the two circular arc half-widths. These
within-gene bounds can be wide and are conditional on the estimated
weights, correlation and variance moderation.
}
\value{
One row per input gene and comparison group. \code{F}, \code{p_diff} and \code{q_diff} give the
interaction statistic, raw p-value and Benjamini-Hochberg adjusted p-value
among tested gene-comparison pairs in the call. \code{reference}, \code{comparison} and
\code{period} state the contrast and cycle.
\code{amplitude_ref} and \code{amplitude_comp} are log2 peak-to-mean
amplitudes, with bounds in \code{amp_low_ref}, \code{amp_high_ref},
\code{amp_low_comp} and \code{amp_high_comp}. \code{phase_ref} and
\code{phase_comp} are peak times in [0, period). Their circular confidence
arcs extend plus or minus \code{phase_halfwidth_ref} or
\code{phase_halfwidth_comp} around the estimate.
\code{amplitude_diff} has bounds \code{amplitude_diff_low} and
\code{amplitude_diff_high}. \code{phase_shift} is the shortest signed shift
in [-period/2, period/2), with positive values indicating a later peak.
Its arc extends plus or minus \code{phase_shift_halfwidth}, wrapping across
cycle boundaries. A half-width of period/2 denotes the full cycle. A group amplitude equal to zero within the numerical precision of the fit
yields a missing group phase and phase shift. \code{status} is \code{ok},
\code{phase_unresolved} for a full-cycle shift interval, \code{filtered},
or \code{nonestimable}. A test can be estimable with unresolved phase.
}
\seealso{\code{\link{detect_rhythms_voom}}}
\examples{
if (requireNamespace("edgeR", quietly = TRUE) &&
    requireNamespace("limma", quietly = TRUE)) {
    time <- rep(c(0, 3, 7, 10, 15, 18, 23), 4)
    group <- rep(c("wild", "mutant"), each = 14)
    set.seed(1)
    counts <- matrix(rpois(100 * length(time), 150), nrow = 100)
    head(compare_rhythms(counts, time, group, reference = "wild"))
}
}

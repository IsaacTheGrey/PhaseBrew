\name{gene_profile}
\alias{gene_profile}
\alias{fit_rhythm_profiles}
\alias{plot.phasebrew_gene_profile}
\title{Plot a gene's fitted rhythm and individual specimens}
\description{Prepare harmonic or voom fits and extract the specimen data and curves for a gene. Plot the full rhythmic signal against elapsed time and an individual component against cycle phase.}
\usage{
fit_rhythm_profiles(expression, time, periods = 24,
                    method = c("harmonic", "voom"), covariates = NULL,
                    donor = NULL, filter_low = TRUE, allow_fractional = FALSE)

gene_profile(fit, gene, period = fit$periods[1L])

\method{plot}{phasebrew_gene_profile}(x, y = NULL, view = c("both", "elapsed", "phase"),
    time_unit = NULL, label_samples = FALSE, ...)
}
\arguments{
\item{expression}{Genes by specimens. Supply numeric normalized expression for harmonic regression, or the full raw count matrix for voom. A numeric sparse Matrix is supported for counts. Supply unique gene and specimen names, or positional names are generated. Each biological specimen is a separate column.}
\item{time}{Finite numeric elapsed times in column order. Times may repeat or be unevenly spaced.}
\item{periods}{Distinct positive prespecified periods, in the same units as time. All listed periods enter the design jointly.}
\item{method}{Use ordinary least squares on normalized expression (\code{"harmonic"}) or the same TMM, voom and weighted model as \code{detect_rhythms_voom} on full raw counts (\code{"voom"}).}
\item{covariates}{Optional data frame or matrix of nuisance covariates, one row per specimen in column order.}
\item{donor}{Optional specimen-level donor ID for the voom consensus correlation model.}
\item{filter_low}{Apply the expression filter in the voom model.}
\item{allow_fractional}{For \code{method = "voom"}, set to TRUE to fit fractional read assignments on the original count scale. The default voom fit requires whole-number counts. For \code{method = "harmonic"}, leave this FALSE and supply normalized expression, which may contain fractional values.}
\item{fit}{Result of \code{fit_rhythm_profiles}. Reuse the same object when viewing several genes.}
\item{gene}{One input gene ID (character). A filtered count gene or a gene with insufficient observations for its harmonic fit raises an error.}
\item{period}{One numeric member of \code{periods} for the phase-folded view.}
\item{x}{Result of \code{gene_profile}.}
\item{y}{Unused.}
\item{view}{Plot both panels, the elapsed-time panel, or the phase panel.}
\item{time_unit}{Optional axis label, e.g. \code{"hours"} or \code{"days"}.}
\item{label_samples}{Label observed points with specimen IDs.}
\item{...}{Graphical parameters passed to the initial base plot in each panel, e.g. \code{ylim}.}
}
\details{
The voom fit retains transformed expression, coefficients and precision weights so extracting additional genes requires no further normalization or count-model fitting. In harmonic mode the shared design is retained and each requested gene is fitted using its observed values. Inspect the fitted first harmonic in relation to the reported harmonic peak and amplitude. An omnibus rhythm can also reflect higher harmonics.

Both curves use the mean fitted nuisance contribution over specimens observed for the gene as a common baseline. The elapsed curve adds all fitted rhythmic components. The folded curve adds just the selected period's component. Each panel adds the specimen's original full-model residual to its corresponding fitted value. The specimen table includes the observed expression and unadjusted fitted values. For a gene with missing expression, a fitted value is returned only when the nuisance effects are estimable at that specimen (for example, its batch is represented among the observed specimens). Donor correlation enters the voom fit as a covariance model.

The elapsed curve spans the supplied collection schedule, including gaps, on a grid shared by all genes. It uses at least 241 points and aims for 32 segments per shortest cycle up to a limit of 100001 points. For very long recordings, use the phase view to resolve fine detail. Close or duplicated specimen times remain distinct rows. Display coordinates at identical times are spread horizontally within their immediate neighborhood. Missing expression is marked by an axis tick. All exported time and phase columns retain the exact coordinates.
}
\value{\code{fit_rhythm_profiles} returns a reusable fit. \code{gene_profile} returns an object with five data frames.
\code{samples} contains \code{sample_id}, \code{time}, \code{phase}, \code{observed}, \code{fitted}, \code{residual}, \code{elapsed_value} and \code{phase_value}, plus \code{donor} or \code{weight} when supplied or fitted.
\code{elapsed_curve} contains \code{time} and \code{value}. \code{phase_curve} contains \code{phase} and \code{value}.
\code{components} contains the period, cosine and sine coefficients, amplitude and peak time for each harmonic. A numerically negligible harmonic has a missing peak. In voom fits, the peak is also missing when the model without that harmonic reproduces the observed expression to numerical precision.
\code{metadata} contains the gene ID, method, selected period, baseline, observed and missing counts, and number of nuisance terms beyond the intercept. Plotting returns the profile invisibly.}
\examples{
time <- c(0, 0, 3.5, 7, 7, 11, 16, 20, 24, 29, 34, 40)
expr <- rbind(clock = 5 + cos(2 * pi * (time - 4) / 24))
fit <- fit_rhythm_profiles(expr, time)
p <- gene_profile(fit, "clock")
plot(p, time_unit = "hours")
head(p$samples)
}
\seealso{\code{\link{detect_rhythms}}, \code{\link{detect_rhythms_voom}}, \code{\link{check_design}}, \code{\link{check_repeated_phase}}}

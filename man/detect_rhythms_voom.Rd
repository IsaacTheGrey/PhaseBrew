\name{detect_rhythms_voom}
\alias{detect_rhythms_voom}
\title{Test fixed periods jointly in raw RNA-seq count data}
\usage{
detect_rhythms_voom(counts, time, periods = 24, covariates = NULL,
                    donor = NULL, filter_low = TRUE, allow_fractional = FALSE)
}
\arguments{
\item{counts}{Nonempty matrix of finite nonnegative raw counts with genes in rows and biological specimens in columns. The default requires whole numbers. A numeric sparse Matrix is supported and converted to a dense matrix for voom. Supply full library count profiles. Each library must have positive depth. Unique gene names are retained, or sequential row IDs are generated.}
\item{time}{Numeric elapsed collection time in count-column order. Missing specimens are omitted from all inputs. Observed specimens can share a timestamp, and collections may be irregular.}
\item{periods}{One or more distinct prespecified positive cycle durations in the same units as time. All periods are fitted together. If time is in hours, a 29.53-day cycle has period 29.53 times 24.}
\item{covariates}{Optional data frame or matrix of complete additive nuisance variables with rows in specimen order. Factor predictors model categorical groups. For factors with unused levels, the fit retains the independent contrasts supported by the observed groups.}
\item{donor}{Optional vector of biological subject IDs in specimen order, for repeated measurements. With repeats, limma estimates a consensus within-subject correlation and uses it in voom weighting and generalized least squares. Multiple subjects, at least two repeat observations beyond the distinct subject count, and three residual degrees of freedom are required. Unique IDs are treated as independent observations.}
\item{filter_low}{Logical. By default edgeR's \code{filterByExpr} uses the full design to filter low-count genes. FALSE includes all genes with positive total counts. Filtered genes remain in the output with missing statistics.}
\item{allow_fractional}{Set to TRUE for fractional read assignments on the original count scale, such as featureCounts output with \code{--fraction}. The model uses the supplied fractions throughout filtering, TMM normalization and voom fitting. Supply counts before library-size normalization or log transformation.}
}
\description{
Fit one sine and cosine per period, and test each coefficient pair conditional on the remaining periods and nuisance effects. TMM effective library sizes, observation-level voom weights and limma empirical Bayes variance moderation are used. This test produces a separate count-model result alongside the permutation-based \code{detect_rhythms} workflow.
}
\details{
The null hypothesis for period P sets both coefficients for P to zero in the full model. The test removes that coefficient pair, refits under the full model's fixed observation weights and donor correlation, and divides the increase in residual sum of squares by twice the full model's empirical Bayes posterior variance from limma. P-values use two numerator degrees of freedom and limma's moderated denominator degrees of freedom. This calculation accounts for gene-specific correlation between fitted sine and cosine coefficients. The fitted peak time is measured from time zero and represents the sinusoid at P conditional on the other fitted effects. This function targets a specified list of periods and does not estimate unknown periods. Inspect sampling coverage before interpreting highly correlated period terms. The design must have full rank and at least two residual degrees of freedom.

For repeated observations, the block correlation assumes a common within-donor correlation irrespective of the time interval between samples. Supply donor IDs for longitudinal specimens or for several specimens drawn from one individual where this approximation is appropriate. The fit uses independent biological donors and does not estimate a serial correlation decay curve. Use counts summed per biological specimen within a cell type for cell-type-specific rhythmicity. Filter and normalize each analyzed population across specimens.

The trend and empirical Bayes moderation borrow information across genes. At least two retained genes and positive retained library sizes are required for a fit. If all genes are filtered, all rows receive \code{"filtered"}. Batch, collection time, donor and count columns must have identical ordering. Timing mistakes in positional metadata cannot be recovered from the count matrix.
}
\value{
A data frame, in period order and then gene order, with \code{gene}, \code{period}, \code{amplitude} (peak-to-mean size in log2 expression units), \code{phase} (peak time in [0, period)), moderated \code{F}, raw \code{p_voom}, BH-adjusted \code{q_voom} over all tested gene-period pairs in this call, and \code{status} (\code{"ok"}, \code{"filtered"}, or \code{"nonestimable"} when a retained gene yields an undefined p-value). When the amplitude is numerically negligible or the reduced model already reproduces expression to numerical precision under the fitted weights and donor correlation, the peak is missing, F is zero and the p-value is one. The \code{"donor_correlation"} attribute reports the fitted consensus correlation with zero for independent samples.
}
\references{
Law CW et al. (2014). voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biology 15, R29. \doi{10.1186/gb-2014-15-2-r29}.

Robinson MD and Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biology 11, R25. \doi{10.1186/gb-2010-11-3-r25}.
}
\examples{
if (requireNamespace("edgeR", quietly = TRUE) &&
    requireNamespace("limma", quietly = TRUE)) {
    set.seed(11)
    time <- sort(runif(36, 0, 24 * 70))
    counts <- matrix(rpois(80 * length(time), 40), 80)
    counts[1, ] <- rpois(length(time), 60 * 2^cos(2 * pi * (time - 4) / 24))
    result <- detect_rhythms_voom(counts, time, periods = c(24, 29.53 * 24))
    result[result$gene == "1", ]
}
}

\name{detect_rhythms}
\alias{detect_rhythms}
\title{Test genes for rhythmic expression at a prespecified period}
\description{Tests biological replicate expression profiles at their actual sampling times using harmonic regression, a rank statistic, and Bayesian harmonic model comparison. A joint permutation test combines the three scores.}
\usage{
detect_rhythms(expr, time, period = 24, covariates = NULL, blocks = NULL,
               permutations = 999L, seed = 1L)
}
\arguments{
\item{expr}{Numeric matrix of normalized, approximately homoscedastic expression, such as variance-stabilized or log-normalized abundance. Rows are genes, columns are biological samples. Gene-level missing observations may be coded as NA. Row names, if supplied, are returned as gene identifiers.}
\item{time}{Finite numeric vector in expression column order. Enter the observed collection times. Replicates may share times, and the spacing and replicate counts may vary. Omit samples that were never collected.}
\item{period}{One positive prespecified cycle duration in the units of \code{time}. For example, use 24 for a daily cycle measured in hours, or 29.53 for a synodic lunar cycle measured in days.}
\item{covariates}{Optional data frame or matrix of additive nuisance covariates with rows in sample order. Factors model categorical effects. The fit conditions numeric predictors for numerical stability. Permutations require matching nuisance values within each block.}
\item{blocks}{Optional vector of exchangeability strata in sample order. This restricts shuffling. Include the block factor in \code{covariates} as well if its mean effect should be fitted.}
\item{permutations}{Number of random permutations, with possible repeated draws. The smallest attainable permutation p-value is one divided by this number plus one. Set this sufficiently high for the intended multiple-testing threshold. Zero requests only the parametric test, Bayes factor and harmonic effect estimates.}
\item{seed}{Integer seed for reproducible permutations, or NULL to use and advance the current random stream. A seeded call restores \code{.Random.seed} and preserves subsequent draws with R's default normal generator. R's Box-Muller generator keeps a second normal deviate outside \code{.Random.seed}. Reseeding discards that cached draw and can change the next normal variate. See \code{\link[base]{Random}}.}
}
\details{
The parametric test compares nuisance terms plus a sine and cosine at the specified period to nuisance terms alone using a partial F test. It assumes independent Gaussian errors with common variance within a gene. The fitted fundamental peak time is measured from time zero. The amplitude is half the fundamental peak-to-trough difference on the input scale.

The observed specimens for each gene must identify both harmonic coefficients after nuisance adjustment. Observations confined to two opposite phases cannot determine the peak or amplitude. When the fit is identifiable but each exchangeability stratum contains only one phase, the harmonic test remains available and the permutation probabilities are missing.

The rank test projects within-gene expression midranks onto one or two sine/cosine pairs, after nuisance adjustment. It uses the proportion of residual rank variance explained, which accommodates monotone transformations and ties. The second harmonic allows for departures from sinusoidal shape, including a signal oscillating twice per specified cycle.

The Bayes factor compares the nuisance-only Gaussian model to a mixture over one and two harmonic pairs with equal prior model weights. Given the nuisance design, each added coefficient vector has a Zellner g-prior with g equal to the gene's observed sample count, with a common flat prior on nuisance coefficients and scale-invariant prior on the error variance. When two pairs lack full rank or residual degrees of freedom, both the rank test and the Bayesian model use the first pair only.

For each gene the observed arrangement and random within-stratum permutations yield marginal upper-tail ranks for all three scores. Their minimum is reranked across those same arrangements. This accounts for dependence between the three scores and for choosing the strongest score. Validity requires that under the null the observations are exchangeable with respect to sampling time within each stratum, conditional on the observed missingness pattern. Serially correlated measurements, unmodeled variance changes over time and informative missingness can violate this assumption. Continuous nuisance covariates can leave no exchangeable time labels. Gene-specific complete cases are used without interpolation.

Before fitting with a positive permutation count, a message gives the p-value floor and the earliest rank that could cross the Benjamini-Hochberg (BH) threshold at 0.05 if every input gene yielded an omnibus p-value. Ties and restrictions on shuffling can raise the attainable minimum. A later rank may cross even if earlier ranks miss their own cutoffs. If fewer genes yield omnibus p-values, a second message reports the tested family size and its earliest possible crossing, or indicates that the family is empty. When the family is nonempty, the \code{permutation_resolution} result attribute contains the plan for its actual size. Use \code{\link{permutation_resolution}} to plan other FDRs or ranks.

The reported adjustment applies to the genes tested in one call. Searching several candidate periods and selecting the strongest result requires additional multiplicity control. Multiple cycles of observation help distinguish recurring patterns from trends. For single-cell counts, a biological sample or donor-time specimen within a cell type is the unit of replication.
}
\value{A data frame in input gene order. \code{gene}, \code{period} and \code{n} identify the feature, period and number of observed samples. \code{amplitude} and \code{phase} are fundamental harmonic estimates, with phase in \eqn{[0, P)} for period P. Phase is missing for numerically zero harmonic signal. \code{p_harmonic} is the partial F-test probability. \code{p_rank} and \code{p_omnibus} are permutation p-values. \code{log_bf} is the natural log Bayes factor for the rhythmic alternative. The corresponding \code{q_harmonic}, \code{q_rank} and \code{q_omnibus} columns are Benjamini-Hochberg adjusted p-values among features with valid results for that test. \code{status} indicates \code{ok}, \code{insufficient_design}, \code{constant_after_adjustment}, or \code{no_exchangeable_times}. In the latter case the parametric and Bayesian summaries can still be available.}
\references{
Liang F et al. (2008). Mixtures of g priors for Bayesian variable selection. Journal of the American Statistical Association 103, 410--423. \doi{10.1198/016214507000001337}.

Phipson B and Smyth GK (2010). Permutation P-values should never be zero. Statistical Applications in Genetics and Molecular Biology 9, Article 39. \doi{10.2202/1544-6115.1585}.
}
\examples{
time <- c(0, 0, 3, 7, 7, 12, 16, 20, 20, 25, 29, 35)
set.seed(4)
expr <- rbind(marker = 4 + cos(2 * pi * (time - 6) / 24) + rnorm(12, 0, .1),
              background = rnorm(12))
detect_rhythms(expr, time, period = 24, permutations = 99)
}

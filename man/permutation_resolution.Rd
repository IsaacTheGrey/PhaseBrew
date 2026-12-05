\name{permutation_resolution}
\alias{permutation_resolution}
\title{Plan permutation resolution for transcriptome-wide inference}
\usage{
permutation_resolution(n_tests, permutations = 999L, fdr = 0.05,
                       target_rank = 1L)
}
\arguments{
\item{n_tests}{Positive number of hypotheses in the planned BH family.}
\item{permutations}{Positive number of randomly drawn permutations.}
\item{fdr}{Target Benjamini-Hochberg false discovery rate.}
\item{target_rank}{Rank in the sorted p-values at which to evaluate the BH threshold.}
}
\description{Compare the smallest possible Monte Carlo p-value with the BH step-up thresholds before running a genome-wide test.}
\value{A one-row data frame containing the inputs, the p-value floor (\code{p_floor}), earliest potentially passing rank (\code{first_possible_rank}, missing when even the final rank cannot pass), \code{bh_threshold} at the target rank and the least permutation count (\code{min_permutations}) whose floor could pass at that rank.}
\details{With B random permutations the floor is 1/(B+1). At rank k the threshold is fdr*k/n_tests. The planner uses the inclusive comparison of the BH-adjusted floor with the requested FDR, following \code{stats::p.adjust}. A passing rank also leads to rejection of all smaller ranks. Budgets above the exact integer range of R doubles are reported at the available precision, with \code{Inf} if no finite budget can pass. Repeated time labels, restricted permutations, tied scores and omnibus calibration may make the effective minimum larger. The calculated budget measures numerical resolution. Sampling variability, power and precision may require more permutations.}
\seealso{\code{\link{detect_rhythms}}}
\examples{
permutation_resolution(20000, permutations = 999, target_rank = 200)
}

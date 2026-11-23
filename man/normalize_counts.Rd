\name{normalize_counts}
\alias{normalize_counts}
\title{Compute log counts per million for bulk or pseudobulk libraries}
\usage{
normalize_counts(counts, prior_count = 0.5)
}
\arguments{
  \item{counts}{Numeric gene-by-sample count matrix with finite, nonnegative
  values. Numeric sparse matrices from the optional Matrix package are supported.
  Each column must have positive total counts.}
  \item{prior_count}{Positive offset on the counts-per-million (CPM) scale.}
}
\description{
Divides each library by its total count, multiplies by one million and
returns the base-two logarithm after adding a constant offset.
}
\details{
Use the full set of quantified genes to compute library totals, then subset
to the genes of interest. This transformation adjusts for total library
depth. Analyses requiring composition correction can supply their own
normalized log-expression matrices to the rhythm analysis functions.
Single-cell matrices should first be aggregated into pseudobulk libraries.
}
\value{A dense numeric matrix of log2(CPM + prior_count), with the same
dimensions and names as the input.}
\examples{
x <- matrix(c(1, 3, 4, 4), 2, dimnames = list(c("g1", "g2"), c("A", "B")))
normalize_counts(x)
}
\seealso{\code{\link{pseudobulk_counts}}}

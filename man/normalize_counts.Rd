\name{normalize_counts}
\alias{normalize_counts}
\title{Compute log counts per million for bulk or pseudobulk libraries}
\usage{
normalize_counts(counts, prior_count = 0.5,
                 method = c("library_size", "TMM"), return_details = FALSE)
}
\arguments{
  \item{counts}{Numeric gene-by-sample count matrix with finite, nonnegative
  values. Numeric sparse matrices from the optional Matrix package are supported.
  Each column must have positive total counts. Fractional read assignments
  on the original count scale are supported.}
  \item{prior_count}{Positive offset on the counts-per-million (CPM) scale.}
  \item{method}{\code{"library_size"} uses each column total.
  \code{"TMM"} uses trimmed mean of M-values composition factors from the
  optional Bioconductor package edgeR.}
  \item{return_details}{Set to \code{TRUE} to also return per-library
  normalization factors and the share assigned to the most abundant feature.}
}
\description{
Divides each library by its effective size, multiplies by one million and
returns the base-two logarithm after adding a constant offset.
}
\details{
Use the full set of quantified genes for normalization, then subset to the
genes of interest. Single-cell matrices should first be aggregated into
pseudobulk libraries. The default assigns every library a factor of one.
TMM uses edgeR's reference selection and scales the library totals by its
normalization factors. Supply the libraries to be compared in the same call.
TMM estimates relative scaling from genes expressed in both a library and the
reference. For a comparison with no shared positive counts, edgeR can warn
and use a factor of one before centering the factors across libraries. With
only one library the factor is one.
}
\value{By default, a dense numeric matrix of log2(CPM + prior_count), with
the same dimensions and names as the input. With \code{return_details = TRUE},
a list containing this matrix in \code{expression} and a data frame in
\code{samples}, in input column order. Its columns are \code{sample},
\code{library_size} (total assigned counts), \code{norm_factor},
\code{effective_library_size} (total times factor), \code{top_gene} (first
maximum in input row order), and \code{top_fraction} (that feature's count
divided by the original column total). When names are absent, \code{sample}
and \code{top_gene} use the one-based column or row position as a string.}
\examples{
x <- matrix(c(1, 3, 4, 4), 2, dimnames = list(c("g1", "g2"), c("A", "B")))
normalize_counts(x)
normalize_counts(x, return_details = TRUE)$samples
}
\seealso{\code{\link{pseudobulk_counts}}}

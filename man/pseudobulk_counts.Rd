\name{pseudobulk_counts}
\alias{pseudobulk_counts}
\title{Aggregate single-cell counts within biological samples}
\usage{
pseudobulk_counts(counts, cell_data, sample_col = "sample_id",
  time_col = "time", cell_type_col = NULL, min_cells = 1L)
}
\arguments{
  \item{counts}{A numeric gene-by-cell raw count matrix. Numeric sparse
  matrices from the optional Matrix package are supported. Column names
  are unique cell identifiers.}
  \item{cell_data}{A data frame whose row names are the same set of cell
  identifiers as the count column names, in any order. Each selected column
  name must occur exactly once and identify a vector with one value per cell.}
  \item{sample_col}{Name of the column identifying a biological sample
  collected at one time. Use a separate sample identifier for each collection
  from a repeatedly measured donor.}
  \item{time_col}{Name of the numeric collection-time column. Use the same
  units as the period used in the subsequent rhythm analysis.}
  \item{cell_type_col}{Optional name of the cell-type column. If supplied,
  counts are summed within sample and cell type.}
  \item{min_cells}{Minimum number of observed cells to retain a group.
  The function raises an error if every group falls below this cutoff.}
}
\description{
Sums the raw counts of cells belonging to each observed biological sample,
optionally within cell type. Samples collected at the same time retain
separate columns. Groups absent from the input have no output column.
}
\details{
For a cell-type-specific rhythm analysis, subset the result to a single
cell type before normalization and testing. Aggregates from the same donor
can still be dependent. Keep donor identity in the study metadata when
planning an analysis of repeated collections.
}
\value{A list with \code{counts}, a gene-by-observed-group matrix (sparse
for sparse inputs), and \code{samples}, a data frame with \code{sample_id},
\code{time}, optional \code{cell_type}, and \code{n_cells}. The row names of
\code{samples} match the column names of \code{counts}. Groups follow their
first appearance among count columns. When grouping by cell type, the name
joins the sample ID and the cell type with a vertical bar. Within each label,
a percent sign becomes \code{\%25} and a vertical bar becomes \code{\%7C}.
Names are stable across cell reordering and subsetting. The \code{sample_id}
and \code{cell_type} fields retain their original labels.}
\references{Amezquita et al. (2020). Orchestrating single-cell analysis
with Bioconductor. Nature Methods, 17, 137--145.
\doi{10.1038/s41592-019-0654-x}.}
\examples{
x <- matrix(1:15, 3, dimnames = list(letters[1:3], paste0("c", 1:5)))
cells <- data.frame(sample_id = c("A", "A", "B", "B", "C"),
                    time = c(0, 0, 0, 0, 5.5),
                    cell_type = c("T", "T", "T", "B", "T"),
                    row.names = colnames(x))
pb <- pseudobulk_counts(x, cells, cell_type_col = "cell_type")
sel <- pb$samples$cell_type == "T"
normalize_counts(pb$counts[, sel, drop = FALSE])
}
\seealso{\code{\link{normalize_counts}}}

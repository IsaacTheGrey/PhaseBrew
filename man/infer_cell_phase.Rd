\name{infer_cell_phase}
\alias{infer_cell_phase}
\title{Estimate phase for individual cells from raw UMI counts}
\usage{
infer_cell_phase(counts, markers, reference_expression, reference_time,
                 period = 24, min_detected = 3L)
}
\arguments{
\item{counts}{Raw nonnegative whole UMI counts from all assayed genes, with
unique gene IDs in rows and unique cell barcodes in columns. A numeric matrix
or a numeric sparse matrix from \pkg{Matrix}.}
\item{markers}{Character vector of unique marker IDs selected in independent
training data.}
\item{reference_expression}{Timed profiles from the matching species, cell
type and assay. Give one profile per independent biological specimen in
columns, with marker IDs in rows. Supply natural-log \code{log1p(CP10k)}
values. For example, average the log-normalized expression of cells of the
same type within each training animal.}
\item{reference_time}{Collection times in reference column order, or named
by reference column ID. Times and period must share units.}
\item{period}{Positive cycle length, by default 24 in hours.}
\item{min_detected}{Minimum number of usable panel genes with at least one
UMI in the cell. An integer of at least three. The default of three is a
screening heuristic. Choose the threshold on training animals and assess
retention and error on held-out animals.}
}
\description{
Scores cells using the within-specimen model in \code{\link{infer_phase}}.
Both zero-depth cells and cells with too few detected markers receive missing
phases. Every barcode is retained in its original order.
}
\details{
The panel is restricted to matched genes with finite values throughout the
reference and positive expression in at least one reference specimen. In
eligible cells, each panel count is divided by the full cell library total,
multiplied by 10,000, and transformed with the natural logarithm of one plus
that value. Observed zeros remain zero. For sparse assays only the selected
marker expression of eligible cells is converted to a dense matrix.

Use a separate analysis for each cell type. Report the fraction scored and
circular error by held-out animal. Agreement with collection phase depends on
entrainment. Interpreting a score as the intrinsic phase of a single cell
requires an independent phase readout. The \code{single-cell-pseudobulk}
vignette includes a worked example.
}
\value{
One row per barcode, with \code{cell}, \code{n_detected}, \code{phase}
(time units from zero up to the period), and \code{status}. The status is
\code{too_few_detected} below the detection threshold. Eligible cells retain
the status returned by \code{\link{infer_phase}}, including \code{ok} for a
computable point estimate. All other statuses have missing phases.
}
\examples{
peaks <- c(a = 0, b = 6, c = 12, d = 18)
t <- seq(0, 21, by = 3)
ref <- 2 + cos(2 * pi * outer(peaks, t, "-") / 24)
umi <- cbind(cell1 = c(4, 2, 0, 1, 200), cell2 = c(1, 0, 0, 0, 80))
rownames(umi) <- c(names(peaks), "other")
infer_cell_phase(umi, names(peaks), ref, t)
}

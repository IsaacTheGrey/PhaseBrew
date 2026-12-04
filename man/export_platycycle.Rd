\name{export_platycycle}
\alias{export_platycycle}
\title{Export gene profiles for the platycycle time-course viewer}
\usage{
export_platycycle(fit, genes, directory, view = c("elapsed", "phase"),
                  period = fit$periods[1L], time_unit = "hours")
}
\arguments{
\item{fit}{A reusable fit from \code{\link{fit_rhythm_profiles}}.}
\item{genes}{Character vector of gene identifiers. The viewer matches case-insensitively.}
\item{directory}{New folder within an existing directory for the three export files.}
\item{view}{Elapsed-time or phase-folded view, as in \code{\link{gene_profile}}.}
\item{period}{One of the fitted periods for phase folding and viewer metadata.}
\item{time_unit}{Label for the units already used in time and period.}
}
\description{Writes the plotted specimen values and fitted curves to wide expression and metadata CSVs. The viewer configuration groups the real specimens and fitted values into separate traces.}
\details{Use the exported folder as the viewer's data directory and include the object in \code{config.json} as an entry in its DATASET_CONFIG. If combining exports in one data directory, put each export in its own subdirectory and prefix the two file paths in the corresponding configuration. Supply distinct kind values if adding several exports for the same view. For a panel consisting entirely of numeric-like or boolean-like gene IDs, or containing a missing-value token such as \code{NA}, the export prefixes every viewer gene ID with \code{gene:}. Search for \code{gene:001}, for example. This preserves significant leading zeros and prevents CSV type inference from collapsing distinct genes. The source specimen ID is in the replicate column of specimen rows. When a specimen ID matches a missing-value token, all specimen labels receive the prefix \code{specimen:} to retain their identities. Empty measurements are omitted by the viewer. Plot values already use the fitted expression scale. Preserve the supplied normalization and grouping settings.}
\value{The output directory, invisibly.}
\seealso{\code{\link{gene_profile}}}

\name{check_repeated_phase}
\alias{check_repeated_phase}
\title{Compare observed expression one cycle apart}
\description{
Compare mean normalized expression at two collections separated by one
prespecified period. Summaries and per-gene differences are computed within
each group.
}
\usage{
check_repeated_phase(expression, time, period = 24, group = NULL,
                     threshold = 1, min_replicates = 1L)
}
\arguments{
  \item{expression}{Numeric matrix of normalized expression with genes in rows
  and specimens in columns. Missing values are allowed. Use unique, nonempty
  gene names or omit row names to use one-based row numbers as identifiers.}
  \item{time}{One finite elapsed collection time per specimen, in matrix
  column order. Supply the original times before folding onto the period.}
  \item{period}{One positive finite cycle duration in the same units as
  \code{time}.}
  \item{group}{Optional group labels in matrix column order, such as genotype.
  The default pools all columns in a single group named \code{"all"}.}
  \item{threshold}{Nonnegative finite cutoff in the input expression units.
  The default counts changes of at least one unit in either direction. On a
  log2 expression matrix this is a difference of one log2 unit between means.}
  \item{min_replicates}{Positive integer. A gene needs this many observed
  expression values at each collection to contribute a difference.}
}
\details{
Within a group, specimens collected at the same elapsed time contribute to
one mean per gene. The function matches observed times one period apart,
allowing for floating-point roundoff. For times 2, 26 and 50 at period 24,
the comparisons are 2 to 26 and 26 to 50. Skipping hour 26 leaves a 48-hour
gap and neither pair is available. Irregularly sampled phases are compared only
when the corresponding collection one cycle later is present.

Time matching allows numerical roundoff up to the smaller of one
ten-billionth of a period and eight machine epsilons times the largest of the
period and the absolute times being compared. If distinct visits give an
ambiguous one-period match, the function reports an error. For scheduled
visit times recorded approximately, supply the intended times only if the
study design supports treating the collections as simultaneous.

The difference is the later mean minus the earlier mean on the supplied scale.
For log expression, the function averages the log values at each time. Use the
same normalization and feature selection when comparing groups or experiments.
The summaries describe observed agreement. Formal inference with paired donors
or batch adjustment requires a separate model. Biological variation,
experimental conditions, and library composition can all affect agreement.
}
\value{
A list of two data frames. Both use \code{group}, \code{time_early} and
\code{time_late} to identify each comparison. When there are no eligible
collection-time pairs, both tables have zero rows.

\code{summary} has one row per observed group and time pair. \code{n_early}
and \code{n_late} count all specimens at the two collections. \code{n_features}
counts genes meeting \code{min_replicates} at both times.
\code{median_difference} and \code{median_abs_difference} summarize the
signed and absolute differences over those genes. \code{n_at_threshold}
and \code{fraction_at_threshold} report how many and what fraction have an
absolute difference greater than or equal to \code{threshold}. If no genes
qualify, both counts of features are zero and the medians and fraction are
\code{NA}.

\code{features} has one row per input gene for every time pair. It reports
\code{gene}, observed counts \code{n_early} and \code{n_late}, observed
means \code{mean_early} and \code{mean_late}, and \code{difference}.
A mean is \code{NA} when its collection has no observed values for that gene.
The difference is \code{NA} if either count is below \code{min_replicates}.
}
\examples{
time <- c(2, 2, 8, 8, 26, 26)
expr <- rbind(stable = c(4, 6, 8, 8, 6, 4),
              shifted = c(2, 4, 5, 6, 4, 6))
agreement <- check_repeated_phase(expr, time, period = 24, min_replicates = 2)
agreement$summary  # One of two genes changed by at least one unit.
agreement$features
}
\seealso{\code{\link{check_design}}, \code{\link{normalize_counts}},
\code{\link{gene_profile}}}

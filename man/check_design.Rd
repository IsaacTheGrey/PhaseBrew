\name{check_design}
\alias{check_design}
\alias{print.phasebrew_design}
\alias{plot.phasebrew_design}
\title{Evaluate phase coverage and aliasing of prespecified rhythms}
\description{Examine an experimental schedule before fitting gene expression.
The diagnostics use the actual collection times and preserve all specimens,
including replicates at the same time.}
\usage{
check_design(samples, periods = 24, time_col = "time", covariates = NULL,
             alias_threshold = 0.95, group = NULL, reference = NULL)

\method{print}{phasebrew_design}(x, ...)

\method{plot}{phasebrew_design}(x, y = NULL, ...)
}
\arguments{
\item{samples}{Finite numeric elapsed times in a common unit, or a data frame with one row per biological specimen and a numeric time column. Elapsed time should retain the cycle number.}
\item{periods}{Distinct positive periods in the same units as collection time. Optional unique, nonempty names label the periods.}
\item{time_col}{Name of the numeric elapsed-time column if supplying a data frame.}
\item{covariates}{Optional nuisance variables. Supply a data frame or matrix in sample order, or names of columns of \code{samples}. Categorical variables can be factors. Constant columns have no effect.}
\item{alias_threshold}{A canonical correlation at or above this value flags near-aliasing or near-confounding. The default 0.95 is a descriptive threshold.}
\item{group}{Optional group labels in specimen order or the name of a column of
\code{samples}. Supply genotypes here to check each comparison with the reference.}
\item{reference}{Reference group for comparisons. Required for more than two
observed groups. For two groups the default follows \code{\link{compare_rhythms}}.}
\item{x}{A result from \code{check_design}.}
\item{y}{Unused.}
\item{...}{Additional arguments to the data frame printer or plotting function.
Named graphics arguments such as \code{main}, \code{xlab}, \code{ylim}, \code{pch}
and \code{cex} override the defaults in each panel.}
}
\details{
Each candidate period contributes a cosine and sine at its fundamental frequency.
After removing an intercept, \code{phase_rank} is the number of estimable directions.
The same count after projecting out nuisance covariates gives \code{adjusted_rank}.
Removing the space spanned by the other periods as well gives \code{joint_rank_gain}.
An unrestricted amplitude and peak phase at a given period require two directions.
The numerical rank check accounts for roundoff in the harmonic columns and
for dependencies that the model's linear solver cannot resolve.
The voom count model requires at least two residual degrees of freedom.
Displayed phase positions use the observed times. The distinct slot count
and gap summaries round fractions of a cycle to ten decimal places. For
the harmonic fits, repeated phases that differ only by estimated time
arithmetic roundoff share a phase value. The comparison tolerance is capped
at \eqn{10^{-10}} of a cycle.

Canonical correlations are computed as singular values of the cross-product of
orthonormal bases. The maximum correlation describes how closely at least
one linear combination of the sine and cosine terms can be reproduced.
\code{nuisance_correlation} compares centered harmonic terms with centered covariates.
\code{other_correlation} compares a candidate period with all remaining periods
after nuisance adjustment. A comparison involving a rank-zero space gives
\code{NA}. Period-wise status reports the first issue, in order of insufficient
phase coverage, confounding with covariates, aliasing with other periods,
redundant covariates, inadequate residual degrees of freedom, near-confounding,
or near-aliasing.
Inspect the individual columns to see simultaneous issues.

A large unsampled arc or short observation span can produce imprecise
estimates even with full rank. The diagnostic concerns the collection schedule.
Power also depends on the biological effect, noise and dependence among samples.
For cell-type-specific analyses, use the specimens with observed pseudobulks in that type.

With \code{group}, the comparison check uses the specimens from each reference
and comparison pair. For each supplied period separately it checks phase
coverage in both groups, whether the group and its rhythms are distinguishable
from the supplied covariates, and residual degrees of freedom for the count fit.
It assumes independent specimens. Estimability describes the fixed model's
rank and residual degrees of freedom. Phase precision, power, and the causes
of a difference between groups also depend on the experimental conditions.
}
\value{
\code{check_design} returns a \code{phasebrew_design} list.
\code{coverage} gives one row per period with its label, duration, elapsed span in
cycles, distinct observed phase count, start and end of the largest unsampled
arc, gap length and fraction, ranks, correlations and status. Arc endpoints
are in the supplied time units. An end before its start indicates an arc crossing
phase zero. With one sampled phase the gap equals a whole cycle.
\code{alias} gives pairwise maximum canonical correlations after nuisance
adjustment and flags values meeting the threshold. \code{phases} gives one row
per specimen and period with specimen index, collection time and phase.
\code{model} gives sample and unique time counts, nuisance rank including
the intercept, joint design rank and residual degrees of freedom.
\code{alias_threshold} records the requested threshold.
When groups are supplied, \code{comparison} contains one row per contrast and
period, with specimen and phase-slot counts per group, each group's largest
unsampled arc in the period's units (\code{largest_gap_ref} and
\code{largest_gap_comp}), residual degrees of freedom, and status.
\code{coverage}, \code{alias}, \code{phases} and
\code{model} continue to describe the pooled schedule.
The print and plot methods return \code{x} invisibly.
In the plot, each point is one collection time, with symbol area proportional
to the number of specimens collected there.
}
\seealso{\code{\link{compare_rhythms}}, \code{\link{simulate_design}},
\code{\link{check_repeated_phase}} for observed expression at repeated phases.}
\examples{
# Both periods and elapsed time are in hours.
samples <- data.frame(time = c(0, 0, 4, 15, 27, 69, 188, 355, 530, 711, 965, 1400),
                      batch = rep(c("A", "B"), 6))
design <- check_design(samples, c(daily = 24, lunar = 29.53 * 24),
                       covariates = "batch")
design$coverage
design$alias
plot(design)

plan <- expand.grid(time = seq(0, 20, by = 4), genotype = c("WT", "mut"),
                    replicate = 1:2)
check_design(plan, group = "genotype", reference = "WT")$comparison
}

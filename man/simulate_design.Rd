\name{simulate_design}
\alias{simulate_design}
\title{Compare planned collection schedules by simulating RNA-seq counts}
\description{
Simulate gene expression with known peak phases under one or more prespecified
clocks. Evaluate each candidate schedule with the joint voom count model and
report the resulting detection and phase estimation performance.
}
\usage{
simulate_design(schedules, periods = 24, n_sim = 50L, n_genes = 300L,
                rhythmic_fraction = 0.2, amplitude = 1, mean_count = 100,
                dispersion = 0.15, dropout = 0, fdr = 0.05, seed = 1L,
                time_col = "time")
}
\arguments{
\item{schedules}{Named list of numeric collection-time vectors or data frames,
each with one entry or row per planned biological specimen. Repeated times
represent distinct specimens. Supply actual elapsed times in common units.
A data frame can also contain a numeric \code{dropout} column.}
\item{periods}{Distinct positive clock durations, optionally named, in collection-time units.
The model fits all requested periods together.}
\item{n_sim}{Number of replicate experiments per schedule. Increase for more precise
Monte Carlo estimates.}
\item{n_genes}{Integer of at least two. Every simulated gene and period contributes
to the prespecified multiple-testing family.}
\item{rhythmic_fraction}{Fraction of genes rhythmic at each period, in [0, 1].
Supply one fraction or one per period in order. Each period gets exactly
\code{round(n_genes * rhythmic_fraction)} positives, sampled independently
across clocks. A gene can carry several rhythms. Set zero for an all-null model.}
\item{amplitude}{Positive peak-to-mean amplitude on the log2 mean-count scale,
as one value or one per period in order. With amplitude 1 a single component
multiplies baseline counts by two at its peak and one half at its trough.}
\item{mean_count}{Positive baseline count before library depth and rhythmic effects.
One value or a vector of length \code{n_genes}, in simulated gene order.}
\item{dispersion}{Nonnegative negative-binomial dispersion: conditional variance
is \eqn{\mu+\mathrm{dispersion}\,\mu^2}. One value or a vector per gene.
Zero gives a Poisson count distribution.}
\item{dropout}{Probability in [0, 1] of losing a planned specimen before
analysis. A schedule's \code{dropout} column overrides this scalar for its
rows. Loss is an independent Bernoulli event for each specimen.}
\item{fdr}{Benjamini-Hochberg cutoff strictly between zero and one.}
\item{seed}{Nonnegative integer seed. The function restores \code{.Random.seed} and preserves subsequent draws with R's default normal generator. R's Box-Muller generator keeps a second normal deviate outside \code{.Random.seed}. Reseeding discards that cached draw and can change the next normal variate. See \code{\link[base]{Random}}.}
\item{time_col}{Time column to read in schedule data frames.}
}
\details{
Within a replicate experiment the identity and uniform peak phase of each rhythmic
gene are shared by every candidate schedule. Log2 rhythmic effects add across
clocks. Independent specimen library size factors are lognormal with log SD 0.25.
Candidates reuse a random stream within an iteration, enabling paired comparisons.
Specimens are ordered by collection time and then loss probability before
sampling, so equivalent schedules yield identical outcomes regardless of input
row order. Inspect differences by
matching rows in \code{runs} on \code{iteration}. Simulations assume independent
biological specimens and stable sinusoidal rhythms. These inputs do not model
repeated-donor correlation, drifting phases, batch effects or individual cells.
A schedule's time and optional dropout probability determine its simulation.
For a genotype experiment, each schedule should contain the specimens planned
for one genotype. The reported power measures within-genotype rhythm detection.
Use \code{\link{check_design}} with \code{group} to check whether the planned
genotype contrasts can be fitted. Power for a genotype difference requires
simulating its amplitude and phase effects and testing the interaction.
The \code{sampling-design} vignette includes an editable example for phase shifts.

Each realized schedule is checked for estimability, then nonzero genes enter
\code{detect_rhythms_voom} with low-expression filtering disabled. Untestable
pairs receive p=1 in the simulation's BH family of \code{n_genes * length(periods)}
pairs. A design failure or failed model fit yields zero calls and zero recovered
positives. This includes experiments with too few remaining specimens or a
clock aliased with other predictors. Near-aliased, full-rank designs are fit.
The fit rate and phase-estimability rate should accompany any comparison of
power, error or false discoveries.

Power is the fraction of planted gene-clock effects called. False discovery
proportion (FDP) is the fraction of calls assigned to inactive gene-clock pairs,
taking value zero when there are no calls. The wrong-clock rate is the fraction
of inactive pairs called among genes that cycle at another modeled period.
It is undefined with one clock or when no eligible pair exists.
Absolute circular phase error uses all estimable planted effects, including
undetected rhythms. Overall phase error is expressed as a fraction of the
corresponding cycle. Per-period errors are also given in the supplied time
units. Rate denominators and counts are recorded for each trial.

Means weight replicate experiments equally. An undefined metric is missing
and excluded from its summary; check \code{phase_estimable_rate} to see how
many planted phases contribute. Monte Carlo standard errors use the
between-iteration sample standard deviation divided by the square root of the
number of contributing iterations. At least two finite values are needed.
The uncertainty describes simulation precision under the chosen assumptions.
}
\value{
A \code{phasebrew_simulation} list. \code{summary} has one row per schedule
with planned and mean observed sample counts, successful fits, mean true and
false calls, power, FDP, wrong-clock rate, phase estimability, mean phase error
as a fraction of a cycle, and Monte Carlo standard errors (\code{*_mcse}).
\code{by_period} adds \code{period}, \code{period_label} and \code{phase_error}
in that period's time units. \code{runs} and \code{period_runs} contain the
underlying per-iteration counts and metrics with observed sample size, status
and any model failure reason. \code{settings} records the simulation parameters
and effective collection schedules with per-specimen loss probabilities.
}
\seealso{\code{\link{check_design}}, \code{\link{detect_rhythms_voom}},
\code{\link{plot.phasebrew_simulation}}}
\examples{
if (requireNamespace("limma", quietly = TRUE) &&
    requireNamespace("edgeR", quietly = TRUE)) {
    plans <- list(more_times = rep(seq(0, 46, by = 2), each = 2),
                  more_replicates = rep(seq(0, 44, by = 4), each = 4))
    ans <- simulate_design(plans, periods = 24, n_sim = 3, n_genes = 100,
                           dropout = 0.10, seed = 42)
    ans$by_period[, c("schedule", "fit_rate", "power", "power_mcse", "phase_error")]
}
}

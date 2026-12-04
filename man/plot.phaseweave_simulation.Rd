\name{plot.phaseweave_simulation}
\alias{plot.phaseweave_simulation}
\title{Compare operating characteristics across planned sampling schedules}
\usage{
\method{plot}{phaseweave_simulation}(x, y = NULL,
    metric = c("power", "wrong_clock_rate", "fdp"), ...)
}
\arguments{
\item{x}{A result from \code{\link{simulate_design}}.}
\item{y}{Unused.}
\item{metric}{Rate to display across schedules.}
\item{...}{Additional graphical parameters passed to the underlying plot.}
}
\description{Displays the mean rate across simulated experiments with one Monte Carlo standard error on either side. Labels give the planned specimen budget.}
\details{Monte Carlo standard errors describe uncertainty from the finite number of simulations. A single simulation produces a point without a bar. Wrong-clock attribution requires at least two candidate periods and an eligible set of genes.}
\value{The input object, invisibly.}

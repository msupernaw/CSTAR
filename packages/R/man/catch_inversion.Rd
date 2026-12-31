\name{catch_inversion}
\alias{catch_inversion}
\alias{catch_at_fishing_level}
\alias{catch_curve}
\alias{solve_catch_target}
\title{Fixed-abundance catch curves and bounded catch inversion}
\description{Native forward competing-fleet catches and inversion of total catch in numbers or biomass for a single fishing scale with fixed fleet proportions. Scientific specification 0.7.0.}
\usage{
catch_at_fishing_level(numbers, natural, selectivity, fleet_shares,
                       weights, fishing_level, dt = 1)
catch_curve(numbers, natural, selectivity, fleet_shares, weights,
            fishing_levels, dt = 1)
solve_catch_target(numbers, natural, selectivity, fleet_shares, weights,
                   target, catch_type = "numbers", fishing_lower = 0,
                   fishing_upper = 10, dt = 1, catch_tolerance = 1e-8,
                   relative_tolerance = 1e-10, fishing_tolerance = 1e-12,
                   max_iterations = 200)
}
\arguments{
\item{numbers}{Nonempty finite nonnegative starting abundance vector by age. Abundance is held fixed while varying the fishing scale.}
\item{natural}{Matched finite nonnegative natural-mortality rates by age.}
\item{selectivity}{Finite nonnegative fleet-by-age relative selectivity matrix, with at least one fleet. No normalization is implicit.}
\item{fleet_shares}{Nonnegative fleet proportions summing to one within absolute tolerance 1e-12. These are mortality-scale proportions, not catch allocations.}
\item{weights}{Matched nonnegative weights per fish, in explicit mass units. They are validated even for numbers targets.}
\item{fishing_level, fishing_levels}{Finite nonnegative scalar fishing scale or nonempty evaluation grid. Grid order and duplicates are preserved.}
\item{dt}{Finite nonnegative duration matching reciprocal mortality units; default one. No ageing or recruitment occurs within this calculation.}
\item{target}{Finite nonnegative total catch in the requested metric.}
\item{catch_type}{Exactly "numbers" or "biomass". Biomass uses the supplied weight units.}
\item{fishing_lower, fishing_upper}{Finite nonnegative bounds, upper strictly above lower. Bounds are not automatically expanded.}
\item{catch_tolerance, relative_tolerance}{Nonnegative catch tolerances, at least one positive; relative_tolerance must be less than one. Convergence uses absolute residual <= catch_tolerance+relative_tolerance*target.}
\item{fishing_tolerance}{Positive bracket-width tolerance using max(1,lower,upper) scaling. Width termination alone is not convergence.}
\item{max_iterations}{Positive integer-valued numeric scalar no larger than 2147483647.}
}
\details{
For scale f, fleet mortality is f*fleet_shares[j]*selectivity[j,a], total Z is M plus all fleet mortalities, and catch is N*(F/Z)*(1-exp(-Z*dt)). Zero rates have their continuous limiting values. Fleets act simultaneously on the same starting abundance. Weights and rates are constant over the interval. This is not a per-recruit or equilibrium catch inversion.

At positive duration, the catch limit is all vulnerable starting numbers or their weighted biomass. An age is vulnerable only if at least one fleet has positive share and positive selectivity. Zero duration gives a zero limit. Safely above-limit targets return target_above_limit. Comparison uses log space with a conservative 1e-12 log margin near the asymptote. A near-limit converged result means a tolerance fit, not proof of an exact finite root at an asymptotic bound.

A structurally zero metric with a zero target returns non_identifiable and converged=FALSE, even though residual is zero. Positive targets on such a curve are above the physical limit. Other statuses are converged, not_bracketed, fishing_tolerance and max_iterations. Failures return the evaluated bracket endpoint with smaller absolute residual, choosing the lower on a tie. Domain/shape errors and unrepresentable requested outputs raise errors.

The solver computes only the requested metric, so unrelated biomass overflow need not block a count target. Forward summaries and curves require both count and biomass outputs to be representable. Inputs are not mutated. See specs/catch_inversion.md in the repository for full contracts, numerical behavior and sources. Independent scientific review remains pending.
}
\value{catch_at_fishing_level returns fishing_level, dt, numbers_at_start, fishing_mortality, total_mortality, survivors, natural_deaths, catch_numbers, catch_biomass, fleet_catch_numbers, fleet_catch_biomass, total_catch_numbers and total_catch_biomass. Fleet-by-age fields are matrices. catch_curve returns fishing_levels, total_catch_numbers, total_catch_biomass and grid-by-fleet fleet_catch_numbers/fleet_catch_biomass matrices. solve_catch_target returns fishing_level, achieved_catch, target, catch_type, signed residual, residual_tolerance, iterations, evaluations, lower, upper, catch_lower, catch_upper, converged and status. Evaluations include both endpoints and bisection evaluations. Always inspect converged before using the inferred fishing scale.}
\examples{
forward <- catch_at_fishing_level(100, 0, matrix(1, 1, 1), 1, 2, log(2))
forward$total_catch_numbers
answer <- solve_catch_target(100, 0, matrix(1, 1, 1), 1, 2, 50,
                             fishing_upper = 2)
stopifnot(answer$converged)
answer$fishing_level
catch_curve(100, 0.2, matrix(1, 1, 1), 1, 2, c(0, 0.1, 0.5, 1))
}

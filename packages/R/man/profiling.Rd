\name{profiling}
\alias{profiling}
\alias{likelihood_profile}
\alias{profile_likelihood_interval}
\title{Evaluated likelihood profiles and grid-based intervals}
\description{Native profile-table validation and connected sampled threshold intervals. Scientific specification 0.15.0. Nuisance optimization is supplied externally.}
\usage{
likelihood_profile(grid, nll, accepted, reference_parameter,
                   reference_nll, nll_tolerance = 1e-8)
profile_likelihood_interval(profile, cutoff = 1.920729410347062)
}
\arguments{
\item{grid}{Nonempty strictly increasing finite signed vector. Must contain the exact reference_parameter.}
\item{nll}{Matched vector of finite signed nuisance-refitted costs or positive infinity. NaN and negative infinity are errors, even at rejected points.}
\item{accepted}{Matched logical vector without missing values, indicating qualified nuisance refits.}
\item{reference_parameter, reference_nll}{Finite parameter and cost from the intended full fit.}
\item{nll_tolerance}{Finite nonnegative absolute NLL tolerance for anchor consistency and small negative differences.}
\item{profile}{A likelihood_profile result; raw data are revalidated rather than trusting cached deltas or statuses.}
\item{cutoff}{Finite strictly positive NLL increment, not twice that increment. Default is half the usual nominal regular one-parameter 95 percent chi-square threshold.}
}
\details{
Nuisance parameters must have been re-optimized with the parameter of interest fixed. A fixed-nuisance slice is not generally a profile. The core validates supplied data and acceptance flags; it does not run optimizers or establish global nuisance minima.

A point is valid only when accepted and finite. Invalid points retain raw costs and flags and receive an infinite delta sentinel. The sentinel denotes a gap, not a valid high-cost point. An invalid anchor or an accepted cost below the reference beyond tolerance prevents interval reporting. Small negative roundoff is clamped to zero and an agreed anchor is pinned to zero.

Interval searches move outward from the reference through adjacent valid below-threshold points, including exact plateaus. The first valid strictly outside point supplies a bracket. Crossings are linearly interpolated in grid coordinates, or use an exact threshold point. Failed refits block the search without being skipped. A grid limit does not establish an unbounded or support-clipped interval. No extrapolation or automatic refinement occurs.

Complete means both sides of the sampled component containing the reference have brackets; it is not proof that the whole confidence set is connected or fully explored. sampled_components counts contiguous sampled acceptance runs and may be split by failures. Default asymptotic likelihood-ratio calibration can be unsuitable at boundaries, with weak identification, small samples, penalties or arbitrary weights. See the repository specification and optional nuisance-refitting examples.
}
\value{
Profile tables contain grid, nll, accepted, valid, delta_nll, reference_parameter, reference_nll, nll_tolerance, status, usable, failed_points and accepted_points. Table status is ok, invalid_anchor or better_minimum.

Interval results contain profile, cutoff, lower, upper, lower_status, upper_status, lower_bracket, upper_bracket, complete, status and sampled_components. Endpoints/brackets are NULL when unavailable. Side statuses are grid_point, interpolated, failed_refit, grid_limit or invalid_profile. Overall status is complete, incomplete, invalid_anchor or better_minimum. Arrays are fresh.
}
\examples{
p <- likelihood_profile(-2:2, c(4, 1, 0, 1, 4), rep(TRUE, 5), 0, 0)
profile_likelihood_interval(p, 1.5)
}

\name{bootstrap_interval}
\alias{bootstrap_interval}
\title{Summarize supplied bootstrap fits with percentile or basic intervals}
\description{Computes accepted-fit bootstrap moments and linear-interpolated intervals while retaining explicit failure counts. Performs no simulation or optimization.}
\usage{
bootstrap_interval(estimate, replicate_estimates, accepted,
                    confidence = 0.95, method = "percentile")
}
\arguments{
\item{estimate}{Original finite numeric scalar estimate.}
\item{replicate_estimates}{Nonempty numeric vector. Missing values are allowed only at rejected entries; infinite values are always errors.}
\item{accepted}{Matched logical vector with no missing flags. The caller owns refit convergence qualification.}
\item{confidence}{Finite scalar strictly between zero and one.}
\item{method}{Exactly percentile or basic. Basic intervals are reflected about the original estimate and are not clipped to support.}
}
\details{With B accepted fits, reports the bootstrap mean, bias relative to the original estimate, sample SD with denominator B-1, and bias Monte Carlo SE equal to the SD divided by sqrt(B). The latter assumes independent accepted draws and is not an endpoint error estimate. Quantiles use type-7 linear interpolation, computed symmetrically from both tails.

At least two accepted fits are required for intervals and sample SE. One accepted fit supplies only mean and bias; none supplies no statistics. Rejected entries remain in the raw arrays and counts. A partial report conditions on accepted fits and does not certify nominal coverage. Degenerate samples are retained with zero SD. Coordinates, bounds, resampling design and method calibration remain the caller's responsibility.}
\value{A list containing estimate, replicate_estimates, accepted, successful_estimates, attempted, successful, failed, confidence, method, bootstrap_mean, bias, standard_error, bias_mc_standard_error, lower, upper, status and usable. Unavailable statistics are NULL. Status is ok, partial or insufficient_success. Usable denotes numerical availability, not statistical validity.}
\examples{
r <- bootstrap_interval(3, c(1, 2, 3, 4, 5), rep(TRUE, 5))
stopifnot(r$status == "ok", r$successful == 5,
          abs(r$lower - 1.1) < 1e-12, abs(r$upper - 4.9) < 1e-12)
p <- bootstrap_interval(1, c(NaN, 0, 1, 3), c(FALSE, TRUE, TRUE, TRUE))
stopifnot(p$status == "partial", p$failed == 1)
}

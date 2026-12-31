\name{box_gradient_diagnostics}
\alias{box_gradient_diagnostics}
\title{First-order gradient diagnostics for a closed parameter box}
\description{Checks the signed gradient residual for minimizing a differentiable objective subject to coordinate bounds. Uses exact active-bound equality.}
\usage{
box_gradient_diagnostics(parameters, gradient, lower, upper,
                         gradient_tolerance = 1e-5)
}
\arguments{
\item{parameters}{Nonempty finite numeric vector feasible in the closed box.}
\item{gradient}{Matched finite numeric gradient in the same ordered coordinates as parameters and bounds.}
\item{lower, upper}{Matched numeric bound vectors. Negative infinity is allowed for lower bounds and positive infinity for upper bounds. Finite equal bounds fix a coordinate.}
\item{gradient_tolerance}{Finite nonnegative absolute tolerance for the residual infinity norm.}
}
\details{For minimization, the signed residual is zero at a fixed coordinate, min(gradient, 0) at a lower bound, max(gradient, 0) at an upper bound, and the original gradient in the interior. Bound activity uses exact equality; nearby points are not snapped. Infeasible parameters, missing values, Boolean inputs and mismatched dimensions are errors.

Stationarity is a necessary first-order condition within tolerance, not proof of a minimum or optimizer convergence. The tolerance depends on objective and coordinate scaling. This is separate from the full-gradient semantics of \code{make_fit_result}; preserve backend status and objective checks. No covariance or statistical calibration is implied.}
\value{A list containing parameters, gradient, lower, upper, active_lower, active_upper, fixed, kkt_gradient, gradient_inf_norm, kkt_inf_norm, gradient_tolerance and stationary. Input arrays are copied.}
\examples{
r <- box_gradient_diagnostics(c(0, 1, 2), c(2, -4, -4),
                              c(0, -2, 2), c(2, 1, 2), 0)
stopifnot(r$stationary, r$gradient_inf_norm == 4, r$kkt_inf_norm == 0)
}
\seealso{\code{parameter_bound_diagnostics}, \code{make_fit_result}}

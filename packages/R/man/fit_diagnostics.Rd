\name{fit_diagnostics}
\alias{fit_diagnostics}
\alias{finite_difference_gradient}
\alias{check_gradient}
\alias{parameter_bound_diagnostics}
\alias{make_fit_result}
\title{Dependency-free numerical diagnostics and common fit reports}
\description{Native finite differences, gradient comparison, bound proximity and optimizer-independent fit accounting. Scientific specification 0.13.0. No optimizer dependency.}
\usage{
finite_difference_gradient(objective, parameters, relative_step = 1e-5)
check_gradient(analytic, numerical, absolute_tolerance = 1e-5,
               relative_tolerance = 1e-4)
parameter_bound_diagnostics(parameters, lower, upper, tolerance = 1e-6)
make_fit_result(parameter_names, parameters, optimizer_parameters,
                objective, reported_objective, gradient, optimizer,
                backend_status, message, iterations, evaluations,
                gradient_tolerance = 1e-5, objective_tolerance = 1e-8)
}
\arguments{
\item{objective}{Finite-difference scalar callback, or an assemble_objective result for fit reporting.}
\item{parameters}{Nonempty finite signed parameter vector.}
\item{relative_step}{Finite relative step in (0,0.1].}
\item{analytic, numerical}{Matched finite signed gradients in the same ordered coordinate system.}
\item{absolute_tolerance, relative_tolerance}{Finite nonnegative comparison tolerances, at least one positive; relative tolerance below one.}
\item{lower, upper}{Matched closed bounds; lower may be negative infinity, upper positive infinity. Fixed bounds are allowed. Parameters must lie inside.}
\item{tolerance}{Finite proximity threshold in [0,1), scaled by max(1,abs(parameter),abs(bound)).}
\item{parameter_names}{Matched unique nonempty character labels.}
\item{optimizer_parameters}{Matched finite coordinates used by the optimizer and gradient.}
\item{reported_objective}{Separate backend objective, finite or positive infinity.}
\item{gradient}{Matched finite optimizer-coordinate gradient, or NULL if unavailable. An empty numeric vector is invalid.}
\item{optimizer, message}{Backend name (nonempty) and native detail string (possibly empty).}
\item{backend_status}{Exactly converged, iteration_limit, evaluation_limit, failed or unknown, mapped explicitly by the adapter.}
\item{iterations, evaluations}{Integer-valued counts from -1 to 2147483647; -1 denotes unavailable.}
\item{gradient_tolerance, objective_tolerance}{Finite nonnegative diagnostic thresholds; objective tolerance below one.}
}
\details{
Finite differences use actual forward/backward floating-point distances and unequal central weights, with exactly 2*p+1 calls. Every stencil cost and component slope must be finite. Invalid steps or costs are errors; callback exceptions propagate. No bound projection or one-sided fallback occurs.

Gradient comparison checks absolute error <= absolute_tolerance+relative_tolerance*max(abs(analytic),abs(numerical)). Zero error at zero tolerance has scaled error zero. Bound proximity uses supplied units, marks fixed parameters near both boundaries, and never marks infinite sides near.

Fit accounting reassembles raw objective terms and weights rather than trusting cached totals. Objective consistency requires finite costs within objective_tolerance*max(1,abs(costs)). Diagnostics pass only with a consistent objective and an available gradient whose infinity norm is below its threshold. Qualified convergence additionally requires backend_status equal to converged. Backend failures and independent checks remain separate. Positive infinite costs and unavailable gradients cannot qualify as converged.

These are conservative first-order diagnostics, not Hessian, global optimality or KKT tests. Boundary proximity alone is not a failure. Transformed gradients must include chain-rule derivatives in optimizer coordinates; MLE objectives do not automatically receive density Jacobians. Inputs and nested results use fresh arrays. Optional optimizer demonstrations live outside the production library and default tests.
}
\value{
Finite differences return parameters, objective, gradient, forward_steps, backward_steps, evaluations and relative_step. Gradient checks return analytic, numerical, absolute_errors, tolerances, scaled_errors, absolute_tolerance, relative_tolerance and passed. Bound diagnostics return parameters, lower, upper, lower_distances, upper_distances, near_lower, near_upper, fixed, tolerance and any_near_boundary.

Fit reports return parameter_names, parameters, optimizer_parameters, objective, reported_objective, gradient, gradient_inf_norm, optimizer, backend_status, message, iterations, evaluations, gradient_tolerance, objective_tolerance, objective_consistent, gradient_available, gradient_small, diagnostics_passed and converged.
}
\examples{
g <- finite_difference_gradient(function(x) sum(x*x), c(2, 1))
check_gradient(c(4, 2), g$gradient)
parameter_bound_diagnostics(c(0.02, 3), c(0, 0.5), c(Inf, 5.5))
}

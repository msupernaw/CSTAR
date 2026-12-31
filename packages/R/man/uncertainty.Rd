\name{uncertainty}
\alias{uncertainty}
\alias{finite_difference_hessian}
\alias{covariance_from_hessian}
\alias{delta_method_covariance}
\alias{wald_intervals}
\title{Dependency-free local curvature and uncertainty summaries}
\description{Numerical Hessians from gradients, checked inverse curvature, explicit delta-method propagation and Wald intervals. Scientific specification 0.14.0.}
\usage{
finite_difference_hessian(gradient, parameters, relative_step = 1e-5,
                          symmetry_tolerance = 1e-6)
covariance_from_hessian(hessian, symmetry_tolerance = 1e-8,
                        pivot_tolerance = 1e-12, condition_limit = 1e12,
                        residual_tolerance = 1e-8)
delta_method_covariance(covariance, jacobian, symmetry_tolerance = 1e-8)
wald_intervals(estimates, standard_errors, critical_value = 1.959963984540054)
}
\arguments{
\item{gradient}{Callback returning a matched finite gradient in the supplied coordinates, not a scalar objective.}
\item{parameters, estimates}{Nonempty finite signed vectors.}
\item{relative_step}{Finite relative displacement in (0,0.1].}
\item{symmetry_tolerance}{Finite maximum relative asymmetry in [0,1).}
\item{hessian}{Nonempty finite square NLL curvature matrix.}
\item{pivot_tolerance}{Finite minimum squared scaled Cholesky pivot in [0,1).}
\item{condition_limit}{Finite allowed diagonal-scaled infinity-norm condition estimate, at least one.}
\item{residual_tolerance}{Finite nonnegative maximum scaled inverse residual.}
\item{covariance}{Finite symmetric strictly positive-definite input covariance.}
\item{jacobian}{Finite matrix, rows derived quantities and columns input coordinates.}
\item{standard_errors}{Matched finite nonnegative standard errors.}
\item{critical_value}{Finite strictly positive multiplier; default standard normal two-sided 95 percent value.}
}
\details{
The numerical Hessian differentiates gradient components using actual forward and backward distances, retains the raw matrix and reports relative asymmetry. A successful stencil uses 2*p+1 gradient calls. Callback errors propagate; no clipping or one-sided fallback occurs.

Inverse curvature is computed only after symmetry, diagonal-scaled positive-definiteness, pivot, condition and inverse-residual checks. Accepted raw symmetry roundoff is averaged explicitly. No ridge, pseudoinverse or automatic parameter deletion occurs. Numerically unusable curvature returns a failure status with NULL covariance, standard errors and correlations; invalid input domains raise errors. The condition estimate concerns diagonal-scaled curvature, not the unscaled Hessian. Very small off-diagonal output terms may underflow.

Delta propagation computes J*Cov*J-transpose from a Cholesky factor. Its input must be numerically positive definite; derived rows may be redundant or zero. Result correlations are not computed. Arithmetic overflow is an error. Wald endpoints are estimate plus or minus critical_value times SE and must be finite. Endpoints are not clipped to support; callers can transform working-coordinate intervals explicitly.

These local quantities are asymptotic approximations under appropriate likelihood assumptions, not proof of convergence, identifiability or coverage. Objective weighting/scaling, boundaries, penalties and random effects need separate interpretation. No probability Jacobian is automatically added to an MLE target. All arrays are fresh. See the repository specification and extended optional optimizer examples.
}
\value{
Numerical Hessians return parameters, gradient, raw_hessian, hessian, forward_steps, backward_steps, evaluations, relative_step, symmetry_tolerance, relative_asymmetry and symmetry_passed.

Curvature results contain hessian, relative_asymmetry, symmetry_passed, minimum_scaled_pivot, scaled_condition, inverse_residual, covariance, standard_errors, correlation, status, success and the four thresholds. Status is ok, not_symmetric, not_positive_definite, near_singular, inaccurate_inverse or unrepresentable_covariance. Unavailable fields are NULL.

Delta results contain covariance, standard_errors and jacobian. Wald results contain estimates, standard_errors, critical_value, lower and upper.
}
\examples{
h <- matrix(c(4, 1, 1, 3), 2, 2)
r <- covariance_from_hessian(h)
r$standard_errors
wald_intervals(c(1, 2), r$standard_errors)
delta_method_covariance(r$covariance, diag(c(2, 3)))
}

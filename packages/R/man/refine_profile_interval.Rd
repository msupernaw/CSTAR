\name{refine_profile_interval}
\alias{refine_profile_interval}
\title{Refine likelihood-profile crossing brackets using nuisance refits}
\description{Bisects existing evaluated-profile crossings through caller-supplied qualified nuisance refits. Optimizer packages are not required by this routine.}
\usage{
refine_profile_interval(profile, refit, cutoff = 1.920729410347062,
                        parameter_tolerance = 1e-6,
                        max_evaluations = 100)
}
\arguments{
\item{profile}{An evaluated likelihood profile. Raw fields are revalidated and cached diagnostics rebuilt.}
\item{refit}{Function of one fixed parameter value, returning a list with scalar numeric nll and scalar logical accepted. Costs may be finite signed values or positive infinity. The caller owns nuisance optimization and convergence qualification.}
\item{cutoff}{Positive finite NLL increment, not a deviance threshold.}
\item{parameter_tolerance}{Positive finite absolute width tolerance in the supplied parameter coordinates.}
\item{max_evaluations}{Nonnegative integer total callback budget, shared by both sides, up to 2147483647 minus the initial grid length. Lower is refined first.}
}
\details{Only initial crossing brackets are refined; there is no grid expansion, extrapolation or crossing of known failed refits. Each new point is a bracket midpoint. Qualified finite costs at or below the threshold remain inside, including equality on plateaus. Width convergence precedes evaluation-limit and floating-point precision checks. A converged endpoint is the final bracket midpoint and need not itself have been evaluated.

Rejected or infinite-cost refits block that side. A new accepted minimum below the reference by more than its NLL tolerance invalidates both endpoints. Malformed callback returns and callback exceptions propagate. The input profile is not modified; returned profile data preserve normally returned refits including failures.

Accuracy is conditional on continuous, accurately minimized profiles. Numerical refinement does not certify global minima, discover all components or establish statistical coverage. Full fit-report gradient and backend-status checks remain the caller's responsibility.}
\value{A list with profile, cutoff, parameter_tolerance, max_evaluations, evaluations, lower_evaluations, upper_evaluations, lower, upper, lower_status, upper_status, lower_bracket, upper_bracket, complete, status and sampled_components. Unavailable endpoints and brackets are NULL.}
\examples{
p <- likelihood_profile(c(-2, 0, 2), c(4, 0, 4), rep(TRUE, 3), 0, 0)
r <- refine_profile_interval(p, function(x) list(nll = x*x, accepted = TRUE),
                             cutoff = 0.5, parameter_tolerance = 1e-6)
stopifnot(r$complete, abs(r$lower + sqrt(0.5)) <= 0.5e-6,
          abs(r$upper - sqrt(0.5)) <= 0.5e-6)
}
\seealso{\code{likelihood_profile}, \code{profile_likelihood_interval}}

\name{estimation}
\alias{estimation}
\alias{positive_transform}
\alias{inverse_positive_transform}
\alias{bounded_transform}
\alias{inverse_bounded_transform}
\alias{positive_log_jacobian}
\alias{bounded_log_jacobian}
\alias{assemble_objective}
\title{Scalar parameter transforms and named objective accounting}
\description{Native open-domain scalar transforms, explicit log Jacobians and ordered objective contributions. Scientific specification 0.11.0.}
\usage{
positive_transform(unconstrained)
inverse_positive_transform(value)
bounded_transform(unconstrained, lower, upper)
inverse_bounded_transform(value, lower, upper)
positive_log_jacobian(unconstrained)
bounded_log_jacobian(unconstrained, lower, upper)
assemble_objective(names, contributions, weights = NULL)
}
\arguments{
\item{unconstrained}{Finite real scalar on the unconstrained scale.}
\item{value}{Finite positive scalar or a value strictly inside the supplied bounds.}
\item{lower, upper}{Finite strictly ordered bounds, defining an open interval.}
\item{names}{Nonempty character vector of unique nonempty contribution labels. Order is preserved.}
\item{contributions}{Matched signed numeric vector of finite values or explicit positive infinity. Missing values, NaN and negative infinity are rejected.}
\item{weights}{NULL for unit weights, or a matched finite nonnegative numeric vector. An empty numeric vector is invalid.}
}
\details{
The positive transform is exp(u) with inverse log(x). The bounded transform is lower+(upper-lower)*logistic(u); its inverse is log(x-lower)-log(upper-x). Stable tails and log distances support wide finite bounds. A rounded forward result at zero or an interval endpoint is an error rather than an implicit clamp.

The positive log absolute forward Jacobian is u; the bounded version is log(upper-lower)-abs(u)-2*log1p(exp(-abs(u))). These helpers are independent of rounded forward representability. They are never added automatically: ordinary maximum likelihood under reparameterization uses the likelihood at the transformed parameters without this density change-of-variables adjustment.

Objective assembly retains names, raw terms, weights and weighted terms. Zero weights disable valid infinite costs, with 0*(+Inf) defined as zero. Invalid terms remain errors even at zero weight. Finite input terms must produce finite individual weighted products. The finite total uses scaled compensated summation. A positive aggregate overflow or active explicit infinite cost gives positive infinity; negative aggregate overflow is an error. Negative density NLL contributions are allowed.

No prior, Jacobian, effective sample size, normalization or missing-value filtering is implicit. Inputs are not mutated; returned vectors are fresh. The caller evaluates model terms and handles model domain errors explicitly. See the repository specification and four synthetic recovery examples for full contracts and numerical limits.
}
\value{
Transform and Jacobian routines return numeric scalars. Objective assembly returns a list with names, contributions, weights, weighted_contributions and total.
}
\examples{
x <- positive_transform(-2)
inverse_positive_transform(x)
bounded_transform(0, 0.5, 5.5)
assemble_objective(c("survey", "ages"), c(-1, 3))
}

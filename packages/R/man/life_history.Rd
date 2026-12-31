\name{life_history}
\alias{life_history}
\alias{von_bertalanffy}
\alias{von_bertalanffy_update}
\alias{von_bertalanffy_age}
\alias{von_bertalanffy_rate}
\alias{gompertz_growth}
\alias{logistic_growth}
\alias{richards_growth}
\alias{schnute_growth}
\alias{length_weight}
\alias{weight_length}
\alias{allometric_fecundity}
\alias{maturity_logistic}
\alias{maturity_logistic95}
\alias{maturity_knife_edge}
\alias{mortality_then_tmax}
\alias{mortality_then_growth}
\alias{survival}
\alias{mortality_from_survival}
\alias{longevity_from_mortality}
\alias{normal_length_probability}
\alias{lognormal_length_probability}
\alias{age_length_key}
\title{Fisheries life-history routines}
\description{Native scalar growth, allometry, maturity, mortality and length-distribution routines, and age--length probability matrices. Scientific specification version 0.2.0.}
\usage{
von_bertalanffy(linf, k, t0, age)
von_bertalanffy_update(linf, k, length, dt)
von_bertalanffy_age(linf, k, t0, length)
von_bertalanffy_rate(linf, k, t0, age)
gompertz_growth(linf, k, ti, age)
logistic_growth(linf, k, ti, age)
richards_growth(linf, k, ti, shape, age)
schnute_growth(y1, y2, t1, t2, a, b, age)
length_weight(length, coefficient, exponent)
weight_length(weight, coefficient, exponent)
allometric_fecundity(size, coefficient, exponent)
maturity_logistic(x, x50, slope)
maturity_logistic95(x, x50, x95)
maturity_knife_edge(x, threshold)
mortality_then_tmax(tmax)
mortality_then_growth(k, linf_cm)
survival(mortality, dt)
mortality_from_survival(probability, dt)
longevity_from_mortality(mortality, remaining)
normal_length_probability(lower, upper, mean, sd)
lognormal_length_probability(lower, upper, mean, cv)
age_length_key(means, spreads, edges, distribution = "normal")
}
\arguments{
\item{linf, linf_cm}{Positive asymptotic length; linf_cm must be in centimetres.}
\item{k}{Nonnegative growth rate; strictly positive for inverse growth and the Then estimator. The latter requires annual units.}
\item{t0, ti, age}{Zero-length age, inflection age, and evaluation age, in matching time units.}
\item{length, weight, size}{Nonnegative scalar length, weight, or explicitly chosen size measure.}
\item{dt}{Nonnegative duration; strictly positive for inverse survival.}
\item{shape}{Positive Richards generalized logistic shape.}
\item{y1, y2, t1, t2, a, b}{Schnute endpoint lengths and ages, nonnegative rate a, and real shape b. Require 0 < y1 <= y2, t1 < t2 and t1 <= age <= t2. Zero a and b limits are supported.}
\item{coefficient, exponent}{Positive allometric coefficient and exponent. The coefficient carries the required unit conversion.}
\item{x, x50, x95, slope, threshold}{Age or length coordinate, maturity reference points, positive logistic slope, and knife-edge threshold. Require x95 > x50.}
\item{tmax}{Positive maximum observed age in years.}
\item{mortality}{Nonnegative instantaneous mortality; strictly positive for longevity.}
\item{probability, remaining}{Surviving fractions. Require 0 < probability <= 1 or 0 < remaining < 1.}
\item{lower, upper}{Ordered distribution bounds. Infinite endpoints are allowed; lognormal lower must be nonnegative.}
\item{mean, sd, cv}{Arithmetic length mean, normal standard deviation, or lognormal coefficient of variation. Require mean >= 0 and sd > 0 for normal; mean > 0 and cv > 0 for lognormal.}
\item{means, spreads, edges}{Nonempty, equally sized vectors of age-specific means and spreads, and at least two strictly increasing bin edges.}
\item{distribution}{Exactly "normal" (spreads are SDs) or "lognormal" (spreads are CVs).}
}
\details{
Growth uses explicit von Bertalanffy, Gompertz, logistic, generalized logistic Richards, and endpoint-anchored Schnute parameterizations. Richards is Linf times (1 + shape times exp(-k times (age-ti))) raised to (-1/shape). Schnute interpolates endpoint powers when b is nonzero and endpoint logarithms when b is zero.

Allometry is coefficient times size raised to exponent. Logistic maturity is 1/(1+exp(-slope*(x-x50))); x50/x95 maturity uses slope log(19)/(x95-x50). Knife-edge maturity includes equality in the mature group.

Then mortality estimates are 4.899 times tmax raised to -0.916, or 4.118 times k raised to 0.73 times Linf in cm raised to -0.33. These are point estimates without uncertainty propagation. Survival is exp(-mortality*dt). Inverse survival and longevity use negative log surviving fraction divided by duration or rate, respectively.

Normal length probabilities are untruncated, including possible negative lengths. Lognormal inputs use arithmetic mean, not median. Age--length matrix rows follow input means and columns follow adjacent edges. Partial bin ranges omit tails and are never renormalized. Invalid domains and unrepresentable result overflow raise errors. Scalar arguments do not recycle; matrix construction is the explicit vector interface. Numerical underflow to zero is permitted.

See the repository scientific specification for complete equations and numerical conventions. Scientific review remains pending.
}
\value{A double-precision scalar, or a numeric matrix with one row per supplied mean and one column per bin for age_length_key.}
\examples{
von_bertalanffy(100, 0.2, 0, 5)
length_weight(50, 0.01, 3)
maturity_logistic95(5, 3, 6)
age_length_key(c(10, 20), c(1, 2), c(-Inf, 10, 20, Inf))
}

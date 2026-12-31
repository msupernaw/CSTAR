\name{stochastic_recruitment}
\alias{stochastic_recruitment}
\alias{recruitment_deviation_path}
\alias{recruitment_deviation_diagnostics}
\alias{recruitment_deviation_nll}
\alias{apply_recruitment_deviations}
\title{Gaussian recruitment deviations and explicit lognormal scaling}
\description{Native independent or AR(1) log deviations from supplied innovations, full Gaussian deviation densities and explicit arithmetic-mean or median recruitment scaling. Scientific specification 0.12.0.}
\usage{
recruitment_deviation_path(innovations, sigma, rho = 0,
                          initialization = "stationary", initial = 0)
recruitment_deviation_diagnostics(deviations, sigma, rho = 0,
                                 initialization = "stationary", initial = 0)
recruitment_deviation_nll(deviations, sigma, rho = 0,
                         initialization = "stationary", initial = 0)
apply_recruitment_deviations(baseline, deviations, marginal_means,
                            marginal_variances, parameterization = "mean")
stochastic_recruitment(baseline, innovations, sigma, rho = 0,
                       initialization = "stationary", initial = 0,
                       parameterization = "mean")
}
\arguments{
\item{innovations}{Nonempty finite signed vector interpreted as supplied independent standard normal draws. No RNG is called.}
\item{sigma}{Finite innovation SD, nonnegative for simulation and strictly positive for densities. It is not the stationary marginal SD.}
\item{rho}{Finite autocorrelation strictly between -1 and 1; zero gives independent deviations.}
\item{initialization}{Exactly "stationary" or "conditional".}
\item{initial}{Fixed previous log deviation for conditional initialization; must be zero in stationary mode.}
\item{deviations}{Nonempty finite signed vector of log deviations.}
\item{baseline}{Matched nonempty finite nonnegative recruitment amounts, interpreted under the requested marginal mean/median convention.}
\item{marginal_means}{Matched finite signed Gaussian marginal means supplied explicitly.}
\item{marginal_variances}{Matched finite nonnegative Gaussian marginal variances supplied explicitly.}
\item{parameterization}{Exactly "mean" (arithmetic mean) or "median".}
}
\details{
Transitions are e[t]=rho*e[t-1]+sigma*z[t]. A stationary first draw uses SD sigma/sqrt(1-rho^2), with zero marginal mean and constant marginal variance. A conditional start treats initial as a fixed deviation preceding the first returned element: marginal mean at horizon t is rho^t*initial and variance is sigma^2*sum(rho^(2*j),j=0..t-1). All conditional observations contribute a density term; initial itself is not penalized.

Density functions retain normal constants and scale terms and return densities on log deviations, not recruitment amounts. Sigma zero is a supported deterministic simulation but is rejected by density routines. Extreme valid densities or standardized diagnostics can be infinite. Path SDs and marginal variances must be finite and representable; tiny variances may underflow to zero.

Mean recruitment scaling is baseline*exp(deviation-marginal_mean-marginal_variance/2). Median scaling omits the variance adjustment. Zero baseline gives zero after validation. Joint log scaling avoids an overflowing intermediate multiplier; output overflow is an error and underflow may give zero. Conditional-start scaling centers by its horizon mean, so the baseline must already reflect the intended conditional forecast mean or median. A stock-dependent correlated baseline needs an explicit feedback/conditioning model.

No missing-value filtering, sum-to-zero constraint, internal random generator, spawning lag, time-varying fitted bias correction, prior or random-effect integration is implicit. Supplied vectors do not recycle and are not mutated. See the repository specification for complete numerical and model conventions.
}
\value{
Path construction returns a list with sigma, rho, initialization, initial, deviations, conditional_means, innovation_sds, marginal_means, marginal_variances and standardized_innovations. Diagnostics return path, nll_by_year and total_nll; the NLL routine returns total_nll alone. Scaling returns a numeric vector. Combined recruitment returns baseline, parameterization, path and recruitment.
}
\examples{
r <- stochastic_recruitment(rep(500, 3), c(1, 0, -1), 0.3, 0.6)
r$recruitment
recruitment_deviation_nll(r$path$deviations, 0.3, 0.6)
}

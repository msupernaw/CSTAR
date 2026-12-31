\name{overdispersion}
\alias{overdispersion}
\alias{dirichlet_multinomial_nll}
\alias{dirichlet_multinomial_effective_sample_size}
\alias{dirichlet_multinomial_residuals}
\title{Dirichlet-multinomial likelihood and marginal diagnostics}
\description{Full native Dirichlet-multinomial negative log probability, variance-matched effective sample size and marginal residuals. Scientific specification 0.9.0.}
\usage{
dirichlet_multinomial_nll(counts, probabilities, concentration)
dirichlet_multinomial_effective_sample_size(sample_size, concentration)
dirichlet_multinomial_residuals(counts, probabilities, concentration)
}
\arguments{
\item{counts}{Nonempty finite nonnegative integer-valued vector. Total at most 1000000 for the likelihood, or 9007199254740991 for diagnostics. Diagnostics require a positive total.}
\item{probabilities}{Matched finite vector in [0,1] summing to one within absolute tolerance 1e-12. Accepted roundoff is normalized internally.}
\item{concentration}{Strictly positive finite total concentration theta, giving category parameters theta*probabilities. It is not multiplied by sample size.}
\item{sample_size}{Finite nonnegative integer-valued scalar at most 9007199254740991.}
}
\details{
A Dirichlet composition with category concentrations theta*p is mixed with a multinomial sample. Smaller theta increases overdispersion; large finite theta approaches the multinomial. The NLL retains the full factorial constant. Stable finite logarithmic products are used, with an explicit one-million-count computational limit. Concentration zero and infinity are errors.

Zero-probability categories are structural zeros: zero counts contribute zero, while positive counts give positive infinite NLL. A zero-size sample has NLL zero and effective sample size zero, but residuals require a positive sample. No pseudocounts, missing-value removal or broadcasting occurs.

For positive n the variance inflation is D=1+(n-1)/(1+theta); effective sample size is n/D. Marginal count variance is n*p*(1-p)*D. Standardized residuals divide counts-n*p by its marginal standard deviation. Cells are correlated. A zero-variance match gives zero and a mismatch gives signed infinity. Very small products may underflow in diagnostics; the likelihood uses logarithms of category concentrations.
}
\value{
The likelihood and effective-sample-size routines return scalars. Diagnostics return a list containing sample_size, concentration, variance_inflation, effective_sample_size, probabilities, observed_proportions, expected_counts, count_variances, raw_residuals and standardized_residuals.
}
\examples{
p <- c(0.2, 0.3, 0.5)
dirichlet_multinomial_nll(c(2, 3, 5), p, 10)
dirichlet_multinomial_effective_sample_size(200, 10)
dirichlet_multinomial_residuals(c(2, 3, 5), p, 10)
}

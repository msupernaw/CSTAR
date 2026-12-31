\name{observations}
\alias{observations}
\alias{survey_index}
\alias{age_composition}
\alias{normal_residual}
\alias{normal_nll}
\alias{lognormal_residual}
\alias{lognormal_nll}
\alias{multinomial_nll}
\alias{multinomial_residuals}
\title{Survey prediction and full observation likelihoods}
\description{Native instantaneous survey predictions, age proportions, full scalar normal and lognormal densities, multinomial probabilities and signed residual diagnostics. Scientific specification 0.8.0.}
\usage{
survey_index(numbers, total, selectivity, weights, survey_time,
             catchability = 1, index_type = "numbers")
age_composition(values)
normal_residual(observed, expected, sd)
normal_nll(observed, expected, sd)
lognormal_residual(observed, expected, sdlog, parameterization = "mean")
lognormal_nll(observed, expected, sdlog, parameterization = "mean")
multinomial_nll(counts, probabilities)
multinomial_residuals(counts, probabilities)
}
\arguments{
\item{numbers}{Nonempty finite nonnegative starting numbers by age.}
\item{total}{Matched total instantaneous annual mortality rates by age.}
\item{selectivity}{Matched nonnegative relative survey selectivity, without implicit normalization.}
\item{weights}{Matched nonnegative weights; validated for both index types.}
\item{survey_time}{Fraction of the annual interval in [0,1].}
\item{catchability}{Finite nonnegative scalar catchability.}
\item{index_type}{Exactly "numbers" or "biomass".}
\item{values}{Nonempty finite nonnegative vector with positive total.}
\item{observed, expected}{Finite scalar observation and prediction; both strictly positive for lognormal models.}
\item{sd, sdlog}{Strictly positive finite standard deviation on the original or natural log scale.}
\item{parameterization}{Exactly "mean" (arithmetic mean prediction) or "median".}
\item{counts}{Nonempty finite nonnegative integer-valued vector with total at most 9007199254740991.}
\item{probabilities}{Matched finite vector in [0,1], summing to one within 1e-12. Accepted roundoff is normalized internally.}
}
\details{
Survey abundance is numbers*exp(-total*survey_time); vulnerable numbers multiply relative selectivity. Contributions multiply catchability and, for biomass, weights. No unit conversion is implicit. Age composition normalizes values using maximum scaling and inserts no pseudocounts.

Normal residuals are (observed-expected)/sd. Lognormal residuals are (log(observed)-log(expected))/sdlog plus sdlog/2 for arithmetic mean predictions. Normal NLL retains log(sd), log(2*pi)/2 and half the squared residual. Lognormal NLL additionally retains the log(observed) Jacobian and uses log(sdlog). Density NLLs may be negative.

Multinomial NLL retains factorial constants using a stable deviance calculation. Zero counts at zero probability contribute zero; positive counts at zero probability give positive infinity. An empty sample total gives NLL zero, but residual diagnostics require positive sample size. Pearson residuals divide raw count residuals by sqrt(n*p); standardized residuals use sqrt(n*p*(1-p)). Cells are correlated. Zero variance gives zero for a match and signed infinity for a mismatch.

Missing and non-finite inputs are errors; no recycling, offsets or automatic observation weighting occurs. Extreme valid likelihoods and residuals may be infinite. Biological outputs must be finite; underflow can yield zero. See the repository specification for numerical limits and complete conventions.
}
\value{
Survey prediction returns a list with survey_time, catchability, index_type, numbers_at_survey, vulnerable_numbers_at_age, index_at_age and expected_index. Age composition returns a vector. Scalar likelihoods and residuals return a number. Multinomial diagnostics return a list with sample_size, probabilities, observed_proportions, expected_counts, raw_residuals, pearson_residuals and standardized_residuals.
}
\examples{
p <- age_composition(c(10, 20, 30))
multinomial_nll(c(2, 3, 5), p)
lognormal_nll(10, 10, 0.2)
}

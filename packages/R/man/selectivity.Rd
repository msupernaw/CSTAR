\name{selectivity}
\alias{selectivity}
\alias{selectivity_logistic}
\alias{selectivity_logistic95}
\alias{selectivity_double_logistic}
\alias{selectivity_normal}
\alias{selectivity_double_normal}
\alias{selectivity_tabulated}
\alias{normalize_selectivity}
\alias{selectivity_on_grid}
\title{Age or length selectivity shapes and explicit grid normalization}
\description{Native scalar logistic and Gaussian curves, linear tabulated selectivity, and grid evaluation. Scientific specification 0.4.0. No automatic normalization is applied by scalar curves or tables.}
\usage{
selectivity_logistic(x, x50, slope)
selectivity_logistic95(x, x50, x95)
selectivity_double_logistic(x, ascending50, ascending_slope,
                          descending50, descending_slope)
selectivity_normal(x, peak, sd)
selectivity_double_normal(x, peak, left_sd, right_sd)
selectivity_tabulated(x, knots, values, extrapolation = "constant")
normalize_selectivity(values)
selectivity_on_grid(grid, evaluator, normalize = FALSE)
}
\arguments{
\item{x}{Finite scalar age or length coordinate. Negative or fractional mathematical coordinates are permitted.}
\item{x50, x95}{Logistic reference coordinates; x95 must exceed x50. Selectivity is 0.5 and 0.95 at these points.}
\item{slope}{Positive logistic coefficient, with reciprocal coordinate units. Derivative at x50 is slope/4.}
\item{ascending50, descending50}{Midpoints of the individual logistic limbs, with ascending50 <= descending50. These are not necessarily half-selection points of their product.}
\item{ascending_slope, descending_slope}{Positive coefficients for the ascending and descending logistic limbs.}
\item{peak}{Coordinate of the Gaussian peak, whose value is one.}
\item{sd, left_sd, right_sd}{Positive Gaussian widths in coordinate units.}
\item{knots}{Finite strictly increasing vector of at least two table coordinates.}
\item{values}{Finite nonnegative relative values. Table values must match knots in length; normalization requires a nonempty vector with positive maximum. Values may exceed one.}
\item{extrapolation}{Exactly "constant", "zero" or "error" for queries strictly outside the knots. Endpoint queries always return the supplied endpoint values.}
\item{grid}{Nonempty finite coordinate vector, evaluated in its supplied order. Duplicates are retained.}
\item{evaluator}{A function of one scalar coordinate returning a finite nonnegative scalar.}
\item{normalize}{Scalar logical flag; if TRUE, divide evaluated values by their positive sampled maximum.}
}
\details{
Logistic selectivity is 1/(1+exp(-slope*(x-x50))). The x50/x95 variant uses slope log(19)/(x95-x50). Double logistic is the product of an ascending logistic and a descending logistic. Its raw peak is generally below one.

Normal selectivity is exp(-0.5*((x-peak)/sd)^2), a peak-one shape rather than a probability density. Double normal joins two such limbs at the same peak, using left_sd below the peak and right_sd otherwise. It has no plateau or extra endpoint controls, and is not the Stock Synthesis multi-parameter double-normal pattern.

Tabulated values are interpolated linearly and are not implicitly normalized. Constant extrapolation holds endpoint values; zero extrapolation returns zero strictly outside the range; error extrapolation rejects out-of-range queries. Unsorted, duplicate or nonfinite knots are rejected. All-zero tables and raw grid results are valid, but all-zero normalization is rejected.

Normalization uses only the supplied sampled values. It neither locates the continuous maximum nor modifies the original curve. Changing the evaluation grid can change its normalization factor. Input vectors are not mutated.

Scalar parameters must be finite real values. Scalar routines do not recycle or broadcast. Extreme tail underflow to zero is allowed. Use one consistent age or length unit within a call. See specs/selectivity.md in the repository for complete contracts, numerical behavior, sources and pending scientific review status.
}
\value{A scalar relative selectivity for scalar curves and tables, or a numeric vector for normalization and grid evaluation. Parametric shapes lie in [0,1]; raw table and callback values can exceed one.}
\examples{
selectivity_logistic95(10, 5, 10)
selectivity_double_normal(4, 5, 1, 3)
selectivity_tabulated(0.5, c(0, 1, 2), c(2, 4, 0))
curve <- function(x) selectivity_double_logistic(x, 3, 1, 7, 1)
selectivity_on_grid(0:10, curve)
selectivity_on_grid(0:10, curve, normalize = TRUE)
}

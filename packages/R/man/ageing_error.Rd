\name{ageing_error}
\alias{ageing_error}
\alias{validate_ageing_error}
\alias{ageing_error_normal}
\alias{apply_ageing_error}
\alias{observed_age_composition}
\alias{compose_ageing_error}
\title{Forward ageing error and observed age-bin mapping}
\description{Native conditional ageing-error matrices with true-age rows and observed-bin columns. Scientific specification 0.10.0.}
\usage{
validate_ageing_error(error_matrix)
ageing_error_normal(means, sds, edges)
apply_ageing_error(values, error_matrix)
observed_age_composition(values, error_matrix)
compose_ageing_error(first, second)
}
\arguments{
\item{error_matrix}{Nonempty numeric matrix, rows true ages and columns observed bins. Entries in [0,1]; each row sums to one within absolute tolerance 1e-12. Accepted roundoff is normalized.}
\item{means}{Nonempty finite signed vector of mean assigned ages for each true-age class, including any bias explicitly.}
\item{sds}{Matched finite nonnegative vector of reading standard deviations.}
\item{edges}{Strictly increasing bin edges from negative infinity to positive infinity, with finite internal edges.}
\item{values}{Matched nonempty finite nonnegative vector of expected amounts by true age. Compositions require positive total; mapping amounts permits all zeros.}
\item{first, second}{Valid conditional matrices for true-to-intermediate and intermediate-to-observed transitions. Columns of first match rows of second.}
}
\details{
Each entry E[a,b] is P(observed bin b given true age a). Observed expected amounts are the row-vector product values*E. Supplied amounts keep their units; compositions normalize before mapping and normalize final numerical drift. All routines return fresh arrays and do not mutate inputs. Invalid dimensions, missing or non-finite values and arbitrary non-unit row weights are errors.

Normal reading errors assign complete probability across supplied bins, absorbing tails in the first and last bins. Bins are [lower,upper). Zero SD is deterministic, with exact internal-edge readings in the higher bin. Normal means may be negative and are assigned ages rather than bias offsets. The reading distribution of a true plus group is supplied by the caller.

Successive matrices multiply in the stated order. This represents conditional composition, including deterministic observed-bin aggregation, rather than inverse age correction. Mapping expected values preserves their total mathematically; individual overflowing outputs are errors. Very small terms may underflow.

Observed-bin probabilities can be used in a multinomial likelihood. A Dirichlet-multinomial on observed bins is a separate model assumption: general probabilistic misclassification of a latent true-age Dirichlet-multinomial does not preserve its family or concentration. See the repository specification for complete contracts.
}
\value{
Validation, normal construction and composition return numeric matrices. Amount mapping returns an observed-bin vector; observed composition returns an observed-bin probability vector.
}
\examples{
E <- ageing_error_normal(c(1, 2, 3), c(0, 0.5, 1), c(-Inf, 1.5, 2.5, Inf))
apply_ageing_error(c(100, 50, 20), E)
observed_age_composition(c(100, 50, 20), E)
}

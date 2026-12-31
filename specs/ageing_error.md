# Ageing error and observed age bins

Scientific specification 0.10.0 adds five native routines in C++, R, Julia and Python. C++ uses `<cstar/ageing_error.hpp>` and namespace `cstar::ageing_error`; the other packages export the same names directly. All operations are pure and return fresh arrays.

## Matrix direction and interpretation

An ageing-error matrix E has **true-age rows and observed-bin columns**:

    E[a,b] = P(assigned observed bin b | true age class a)
    observed[b] = sum_a true[a] * E[a,b]

Thus a true-age row vector multiplies E on the right. R and Julia use actual numeric matrices; C++ and Python use rectangular row arrays. Matrices may be rectangular, and age/bin labels remain the caller's responsibility. A six-age population may, for example, map to four observed bins with an observed terminal plus group.

This forward conditional interpretation follows the ageing-error descriptions in the [NOAA Stock Synthesis technical description](https://repository.library.noaa.gov/view/noaa/3172/noaa_3172_DS1.pdf) and the [NOAA sablefish study of known-age readings](https://spo.nmfs.noaa.gov/sites/default/files/04heifet.pdf). A matrix of true-age probabilities conditional on the *observed* reading has the reverse conditioning and cannot simply be used or transposed as this forward matrix.

Every true-age row must assign all probability to the supplied observed bins. No implicit omission, filtering, ageing correction, deconvolution or estimation of reader error occurs. Where reads are unclassified, the caller can supply an explicit unclassified bin and define any subsequent sampling/conditioning model separately.

## Public routines

`validate_ageing_error(error_matrix)` returns a fresh validated copy. The matrix must have at least one row and one column; entries must be finite in [0,1]. Every row must sum to one within absolute tolerance 1e-12. Accepted floating-point roundoff is normalized with a compensated row sum, using the same rule as multinomial probabilities. Arbitrary row weights, all-zero rows, negative/non-finite entries and ragged shapes are errors. No normalizing of invalid rows is implicit.

`ageing_error_normal(means, sds, edges)` constructs E from a normal distribution of assigned numerical age within each true-age class. `means` and `sds` are matched nonempty vectors; means are signed finite real values and SDs are finite nonnegative values in the same age units. Each mean is the mean *assigned age*, not an offset; the caller supplies any bias explicitly. Age labels are not inferred from vector positions. `edges` must be strictly increasing, with first edge -Inf, last edge +Inf, and all internal edges finite. There are length(edges)-1 observed bins. Infinite endpoints ensure complete mass assignment, with lower and upper tails absorbed into the first and last bins.

For sd>0, each entry is the normal probability between adjacent bin edges. Bins are defined as **[lower,upper)**; continuous normal probabilities are unaffected by endpoint choice. With sd=0 the assigned age is deterministic; an exact internal-edge value belongs to the higher bin. A single bin (-Inf,+Inf) is allowed. Calculations use stable normal tail differences and standardization, followed by the matrix validation/roundoff rule. Underflow can make extremely small probabilities zero. Zero SD is supported here independently of the strictly positive SD contract of the existing life-history normal distribution routine.

A normal reading model is a user-selected assumption, not a universal empirical ageing-error model. Supplied tabular matrices can describe asymmetric, multimodal or reader-specific errors. A true terminal plus class needs a representative reading distribution for the fish in that class; simply using its lower age as a normal mean is a modelling choice, not automatic integration over older fish.

`apply_ageing_error(values, error_matrix)` maps a nonempty finite nonnegative vector of expected amounts by true age to observed-bin expected amounts. Its length must equal the number of matrix rows. It preserves units and total amount mathematically, up to floating-point rounding. Fractional expected numbers are valid; this does not randomly reassign observed integer fish. An all-zero vector produces observed zeros. Products and sums use logarithmic scaling to avoid premature underflow. Every individual output must be finite; an overflowing output is an error. The total of several individually finite outputs may itself exceed double range; the function does not return or require a representable aggregate total.

`observed_age_composition(values, error_matrix)` first normalizes true-age expected amounts with `age_composition`, applies E, and normalizes final floating-point drift. It returns observed-bin probabilities. Inputs may be unnormalized expected numbers or already normalized proportions; all-zero and empty vectors are errors. Normalizing before mapping permits compositions from values such as (1e308,1e308), even when their sum or a raw mapped amount would overflow. No pseudocount is inserted. Mathematically this is normalize(values)*E. Start with the sampled/vulnerable **numbers**, after selectivity, when modelling numbers-based survey age samples; biomass index contributions are not age-sample numbers.

`compose_ageing_error(first, second)` returns a conditional matrix for successive true->intermediate->observed steps. The number of columns of `first` must equal the rows of `second`; both are fully validated. The result has rows from `first` and columns from `second`:

    combined[a,c] = sum_b first[a,b] * second[b,c]

This assumes the second classification depends on the intermediate category through the supplied second matrix. It can represent reader error followed by deterministic bin aggregation. It does not assume that two independent reader observations are successive classifications of each other. Tiny output roundoff is bounded to [0,1], then the usual row-validation/normalization rule is applied. No hidden transpose is performed.

## Likelihood integration

Use the resulting observed-bin probabilities with the observed-bin count vector in `multinomial_nll` or another explicitly chosen observation model. Independent per-fish misclassification of a multinomial sample yields a multinomial on the mapped probabilities. A Dirichlet–multinomial can instead be specified directly on observed bins, using the mapped mean and an explicitly chosen observed-scale concentration.

In general, randomly misclassifying fish from a latent *true-age Dirichlet–multinomial* does **not** preserve the Dirichlet–multinomial family or its original concentration. These mapping routines transform means/expected amounts and conditional probabilities; they do not derive that mixture's full likelihood or propagate arbitrary covariance. Deterministic grouping of Dirichlet categories is a special aggregation case, distinct from general probabilistic mixing. The examples' observed-scale DM score is an alternative observation model, not the likelihood of a transformed latent true-age DM.

## Verification and examples

`reference/generate_ageing_error_fixtures.py` independently computes row normalization, matrix products and Gaussian integrals using 120-digit Decimal arithmetic and a power-series integral. Its 90 shared cases include 32 valid scenarios and 58 rejection scenarios. Cases cover asymmetric direction, rectangular plus-group aggregation, row-roundoff acceptance, zero observed columns, zero amounts, very large and very small scales, absorbed tails and deterministic edge placement. Gaussian tail cases include bins between 8 and 9 standard deviations.

Native properties cover total preservation, sequential/composed equivalence, associative matrix composition, composition scaling, normal-age translation/unit scaling, nonmutation and accidental transpose rejection. R also compares ordinary normal rows with its standard normal CDF. Reference comparisons use absolute tolerance 1e-323 plus relative 1e-12, preserving checks on tiny probabilities rather than hiding them with a large absolute tolerance. Ordinary identities use the existing observation-test tolerance.

The four `examples/ageing_error` programs extend the five-year survey trajectory. They construct a biased normal reading matrix for six true age classes, compose it with aggregation into bins 1,2,3,4+, map vulnerable numbers, simulate multinomial observations from common stored uniforms and score those observations. They check total preservation and equivalence to sequential mapping. Biases, SDs and the true-plus-group reading distribution are illustrative supplied inputs.

Independent scientific review remains pending. Empirical estimation of reader matrices, inverse age correction, ageing validation studies, missing-read selection, correlated replicate readers and a latent-DM misclassification likelihood require separate contracts.

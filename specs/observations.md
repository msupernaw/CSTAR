# Observation models and likelihoods

Scientific specification 0.8.0. All eight routines have independent native implementations in C++, R, Julia and Python. C++ uses namespace `cstar::observations` and header `<cstar/observations.hpp>`; other languages export the names directly. Inputs are double-precision real values, never implicitly recycled or broadcast. Functions do not mutate inputs.

## Survey prediction

`survey_index(numbers, total, selectivity, weights, survey_time, catchability=1, index_type="numbers")`

All four vectors must be nonempty, matched, finite and nonnegative. `total` is total instantaneous mortality Z, already including fishing mortality, in reciprocal annual units. Survey time t is in [0,1], relative selectivity s is not automatically normalized and may exceed one, and scalar catchability q is finite and nonnegative. Weights are validated even for numbers indices. Index type is exactly `"numbers"` or `"biomass"`.

For age a, survey abundance is N[a] exp(-Z[a] t), vulnerable numbers are that abundance times s[a], and index contribution is q times vulnerable numbers, additionally multiplied by weight[a] for biomass. `expected_index` is the sum over ages. Weights and q determine index units; no mass conversion is implicit. This is an instantaneous survey, not an integrated catch.

The result has seven fields: `survey_time`, `catchability`, `index_type`, `numbers_at_survey`, `vulnerable_numbers_at_age`, `index_at_age`, `expected_index`. C++ returns a struct, R a list, Julia a named tuple, and Python a dictionary. Products and summation use logarithmic scaling; every requested output must be representable and finite. Underflow may produce zero. Joint scaling can preserve an index contribution even when its unscaled abundance underflows; intermediate rounded fields should therefore not be used to reconstruct extreme results.

`age_composition(values)` returns a probability vector proportional to nonnegative finite input values, using maximum scaling to avoid overflow. Empty and all-zero inputs are errors. No pseudocount or minimum probability is inserted. Use vulnerable **numbers**, rather than biomass contributions, for a numbers-based age sample. This helper does not imply ageing error, fleet sampling or representativeness corrections.

## Scalar observation distributions

`normal_residual(observed, expected, sd)` returns z=(observed-expected)/sd. Observations and predictions may be signed but must be finite; sd must be finite and strictly positive.

`normal_nll(observed, expected, sd)` returns the full negative log density:

    log(sd) + log(2*pi)/2 + z^2/2

`lognormal_residual(observed, expected, sdlog, parameterization="mean")` requires strictly positive finite observation, prediction and log-scale standard deviation. Parameterization is exactly `"mean"` or `"median"`. With arithmetic mean prediction m, log-location mu=log(m)-sdlog^2/2 and residual z=(log(observed)-log(m))/sdlog+sdlog/2. With median prediction, mu=log(expected) and the adjustment is absent. The standard mean/median identities follow the [R lognormal distribution reference](https://search.r-project.org/R/refmans/stats/html/Lognormal.html).

`lognormal_nll` has the same arguments and returns:

    log(observed) + log(sdlog) + log(2*pi)/2 + z^2/2

The Jacobian and normalizing constants are retained. NLLs are scalar contributions to be summed explicitly by a caller; density NLLs can be negative and depend on measurement units. There is no automatic weighting, missing-value removal, censoring, transformation offset or robustification. Zero lognormal observations are errors. Extremely unlikely finite inputs can yield +Inf NLL or signed infinite residuals; valid inputs never intentionally yield NaN. These are exceptions to the finite-output convention for biological routines.

## Multinomial compositions

`multinomial_nll(counts, probabilities)` returns the full negative log probability:

    -log(n!) + sum(log(count[a]!)) - sum(count[a]*log(p[a]))

Counts and probabilities must be matched nonempty vectors. Counts are finite, nonnegative, integer-valued, with total n no larger than 2^53-1 (9007199254740991). This limit preserves exact shared count accumulation. Probabilities are finite in [0,1] and must sum to one within absolute tolerance 1e-12. Accepted roundoff is normalized internally using a compensated sum; arbitrary weights are rejected. Use `age_composition` to normalize expected values explicitly. The [R multinomial distribution reference](https://search.r-project.org/R/refmans/stats/html/Multinom.html) defines the full probability mass.

Zero counts contribute zero even at zero probability. A positive count at zero probability gives +Inf NLL. An all-zero sample has NLL zero after input validation. Factorial terms are retained. A deviance/Stirling-error calculation avoids cancellation from subtracting huge log-factorials near the mode; the single occupied-cell case uses its direct log probability. Small negative roundoff in an otherwise nonnegative NLL is clamped to zero.

`multinomial_residuals(counts, probabilities)` requires the same valid inputs and n>0. Its seven fields are:

| Field | Meaning |
|---|---|
| `sample_size` | n |
| `probabilities` | Accepted, normalized probabilities |
| `observed_proportions` | counts/n |
| `expected_counts` | n*p |
| `raw_residuals` | counts-n*p |
| `pearson_residuals` | (counts-n*p)/sqrt(n*p) |
| `standardized_residuals` | (counts-n*p)/sqrt(n*p*(1-p)) |

Standardization uses marginal binomial variance, not independence between cells. Zero variance gives zero for an exact match and a signed infinity for a mismatch. Rounded probabilities and moments determine these diagnostics; extremely small masses can be retained in the NLL while disappearing in rounded diagnostic moments. These are descriptive residuals, not automatically calibrated tests or effective-sample-size estimates. See [Penn State's multinomial model notes](https://online.stat.psu.edu/stat504/Lesson02) for the marginal variance and covariance structure.

## Verification and remaining scope

`reference/generate_observation_fixtures.py` generates independent high-precision Decimal references: 74 scalar cases, 11 survey scenarios with 77 fields, 10 composition-normalization cases, and 24 multinomial cases with 70 diagnostic fields. The trillion-count balanced case uses an independent central-binomial expansion. Tests include signed values, infinities, tiny probabilities, large scale contrasts, rejection domains, distribution identities, unit scaling and nonmutation. R additionally compares ordinary cases against its standard distribution library. Shared references use absolute 1e-10 plus relative 1e-12 for likelihoods/diagnostics, and absolute 1e-323 plus relative 1e-12 for survey and normalized-composition fields and the tiny-mass likelihood case.

The four examples read the same stored normal innovations and uniforms from `examples/data/observation_draws.csv`, generated with a fixed seed. They simulate normal and mean-parameterized lognormal indices and multinomial age samples, then score them against a five-year population trajectory. This is a worked simulation, not a public RNG API, optimizer or fitted assessment.

Independent scientific review remains pending. Overdispersed compositions, ageing-error matrices, correlated observations, censored data, stochastic recruitment, parameter transformations, automatic differentiation, optimization and uncertainty estimation require separate contracts.

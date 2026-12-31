# Dirichlet–multinomial observations

Scientific specification 0.9.0 adds three independent native routines per language. C++ uses `<cstar/overdispersion.hpp>` and namespace `cstar::overdispersion`; R, Julia and Python export the names directly. The existing observation specification 0.8.0 is unchanged.

## Parameterization and probability

`dirichlet_multinomial_nll(counts, probabilities, concentration)`

The scalar `concentration` is total concentration theta, finite and strictly positive. Category parameters are alpha[a]=theta*p[a]. A latent composition is drawn from Dirichlet(alpha), followed by a multinomial sample of n fish from that composition. Smaller theta increases variation among samples; larger theta approaches the multinomial. Theta is neither the effective sample size nor a multiplier of n. This standard compound-distribution interpretation is described in the [SciPy distribution reference](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.dirichlet_multinomial.html).

The routine returns the full negative log probability, retaining the combinatorial constant:

    -log Gamma(n+1) + sum log Gamma(c[a]+1)
    + log Gamma(theta+n) - log Gamma(theta)
    + sum [log Gamma(theta*p[a]) - log Gamma(theta*p[a]+c[a])]

The probability model and rising-factorial identity are given in [Zhou and Lange (2010), section 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2945396/). Production implementations use finite logarithmic products and the existing stable multinomial routine instead of subtracting large log-gamma values. The first implementation limits the likelihood to **n <= 1,000,000** to bound linear work and temporary storage. It does not silently round, subsample or switch to an approximation beyond this limit. This cap applies even to degenerate and impossible-event inputs. Supporting larger likelihood samples efficiently remains future work.

Counts and probabilities follow the existing multinomial contract: matched nonempty vectors, finite nonnegative integer-valued counts, probabilities in [0,1] summing to one within absolute tolerance 1e-12. Accepted probability roundoff is normalized with a compensated sum. Arbitrary weights are rejected; normalize them explicitly with `age_composition`. Scalar inputs do not recycle or broadcast, and functions do not mutate their inputs.

Exact zero probabilities use the continuous boundary model with structural zero categories: zero counts contribute no factor, while positive counts in such a category give +Inf NLL. A one-category support is deterministic. A sample with n=0 has NLL zero after validation. Concentration zero and infinity are errors; the limiting models are exercised with small or large finite values, and the multinomial can be called explicitly. Category concentration products that underflow are handled through their logarithms. No pseudocount is inserted. Probability-mass NLLs are nonnegative; negative roundoff is clamped to zero.

## Variance and effective sample size

For n>0 define inflation D=(n+theta)/(1+theta)=1+(n-1)/(1+theta). Then:

    E[count[a]] = n*p[a]
    Var[count[a]] = n*p[a]*(1-p[a])*D
    Cov[count[a],count[b]] = -n*p[a]*p[b]*D, a != b
    Var[count[a]/n] = p[a]*(1-p[a])/n_eff
    n_eff = n/D = n*(1+theta)/(n+theta)

`dirichlet_multinomial_effective_sample_size(sample_size, concentration)` returns this variance-matched multinomial sample size. `sample_size` must be a finite nonnegative integer scalar no larger than 2^53-1. For n=0 the function returns zero by explicit convention; for n>=1, 1<=n_eff<=n. A single draw has effective size one for every theta. For fixed n>0, n_eff approaches one as theta tends to zero and n as theta grows. This is a model-implied quantity, not an estimate from residuals or an extra likelihood weight. The variance-matching interpretation is used in [Thorson et al. (2017)](https://apps-afsc.fisheries.noaa.gov/Plan_Team/2022_pop_cie/Thorson%20et%20al%202017%20Dirichlet%20multinomial.pdf).

## Residual diagnostics

`dirichlet_multinomial_residuals(counts, probabilities, concentration)` requires the same domains, except that n must be positive and may be as large as 2^53-1. The likelihood's one-million computational cap does not apply to diagnostics, which run in linear time in the number of categories.

The result is a C++ struct, R list, Julia named tuple or Python dictionary with ten fields:

| Field | Meaning |
|---|---|
| `sample_size` | n |
| `concentration` | theta |
| `variance_inflation` | D |
| `effective_sample_size` | n/D |
| `probabilities` | Accepted, normalized p |
| `observed_proportions` | counts/n |
| `expected_counts` | n*p |
| `count_variances` | n*p*(1-p)*D |
| `raw_residuals` | counts-n*p |
| `standardized_residuals` | raw residual divided by sqrt(count variance) |

These are marginal count residuals; composition cells remain correlated. No Pearson field is provided with an ambiguous Poisson variance denominator. Zero variance gives zero for a matching count and signed infinity for a mismatch. Missing values, non-finite inputs, logical values and invalid domains are errors. Valid impossible events can give +Inf NLL or infinite diagnostics; NaN is not an intended valid output. Underflow and rounding can remove extremely small variance or probability contributions from diagnostics even when the likelihood retains their effect.

## Numerical verification and examples

`reference/generate_overdispersion_fixtures.py` independently evaluates the full log-gamma formula with 900-digit Decimal arithmetic, recurrence and a Stirling expansion. Special cases include the exact uniform beta-binomial mass 1/(n+1) for theta=2, p=(1/2,1/2). Shared fixtures contain 48 likelihood/domain cases, 330 diagnostic fields and 37 effective-sample-size cases. They cover concentration extremes, underflowing category concentrations, accepted probability roundoff, impossible categories, sample zero, one-million likelihood boundaries and the larger diagnostic count limit.

All native suites check permutation invariance, total probability over small count simplices, category aggregation and the large-concentration multinomial limit. Python additionally checks zero-category insertion, categorical single-draw limits and nonmutation; R compares an ordinary case with its base log-gamma expression. Reference comparisons use absolute tolerance 1e-7 plus relative 1e-12 for NLLs, 1e-10 plus relative 1e-12 for diagnostics/effective sizes, and 1e-323 plus relative 1e-12 for the tiny-positive NLL case. The likelihood tolerance accommodates cancellation in large finite-product sums; small ordinary cases are also checked by tighter identities.

The four `examples/overdispersion` programs use the same five-year biological trajectory and stored uniform draws as the observation examples. A Polya urn with category probability (theta*p[a]+counts_so_far[a])/(theta+draws_so_far) produces genuine Dirichlet–multinomial compositions, with theta=10 and 200 fish per year. Each example compares full DM and multinomial scores and reports effective sample size and variance inflation. The shared draws make the examples comparable without requiring identical language RNGs. This simulation is an example, not a new public random generator API.

Independent scientific review remains pending. Ageing-error matrices, estimated concentration, gradients, optimization, larger-sample likelihood acceleration and alternative overdispersed families remain future work.

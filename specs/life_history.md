# Life-history module — scientific specification 0.2.0

This module contains 22 public routines, including the original von Bertalanffy function. Each is implemented independently in C++, R, Julia and Python. This inventory defines the module's current scope; it is not a claim to cover every species-specific life-history model. Stock–recruitment, gear selectivity, movement and population accounting remain separate modules in the development plan.

## Common contract

Scalar model parameters are finite double-precision real values. Python, R and Julia reject logical, complex and vector model parameters; C++ accepts ordinary conversions to its `double` parameters. No scalar routine implicitly recycles or broadcasts. Public routines reject invalid domains using `std::invalid_argument`, `ValueError`, R errors or Julia `ArgumentError`. Invalid result overflow is rejected; representable limiting values and underflow to zero are allowed. Arithmetic that needs an unrepresentable finite age span (Schnute and x50/x95 maturity) is rejected.

Length, size, weight and time units must be consistent within each call. Empirical mortality formulas have specific units given below. Allometric coefficients encode the units of their inputs and outputs. No function silently changes units. No randomness, fitted coefficients or automatic bias corrections are introduced.

For mathematical validation of ordinary outputs use `abs(actual-expected) <= 1e-12 + 1e-12*abs(expected)`. Distribution probability fixtures use absolute tolerance `1e-300` plus relative tolerance `1e-12` so tail errors are not masked. These are test tolerances, not estimates of biological uncertainty.

## Growth

| Routine and parameter order | Definition | Domain and interpretation |
|---|---|---|
| `von_bertalanffy(linf, k, t0, age)` | `linf * (1 - exp(-k*(age-t0)))` | `linf > 0`, `k >= 0`, `age >= t0`; see the dedicated specification |
| `von_bertalanffy_update(linf, k, length, dt)` | `length + (linf-length)*(1-exp(-k*dt))` | `0 <= length <= linf`, `linf > 0`, `k >= 0`, `dt >= 0` |
| `von_bertalanffy_age(linf, k, t0, length)` | `t0 - log(1-length/linf)/k` | `linf > 0`, `k > 0`, `0 <= length < linf`; asymptotic length has no finite inverse age |
| `von_bertalanffy_rate(linf, k, t0, age)` | `linf*k*exp(-k*(age-t0))` | Original growth domain; output length per time |
| `gompertz_growth(linf, k, ti, age)` | `linf*exp(-exp(-k*(age-ti)))` | `linf > 0`, `k >= 0`; `ti` is inflection age for positive k |
| `logistic_growth(linf, k, ti, age)` | `linf/(1+exp(-k*(age-ti)))` | `linf > 0`, `k >= 0`; `ti` gives half the asymptote |
| `richards_growth(linf, k, ti, shape, age)` | `linf*(1+shape*exp(-k*(age-ti)))^(-1/shape)` | `linf > 0`, `k >= 0`, `shape > 0`; generalized logistic variant; `shape=1` is logistic, positive shape tending to zero is Gompertz |
| `schnute_growth(y1, y2, t1, t2, a, b, age)` | Endpoint-anchored Schnute interpolation as defined below | `0 < y1 <= y2`, `t1 < t2`, `t1 <= age <= t2`, `a >= 0`, finite b |

Schnute uses `f=(1-exp(-a*(age-t1)))/(1-exp(-a*(t2-t1)))` for positive a, or `(age-t1)/(t2-t1)` for a=0. For b nonzero, length is `((1-f)*y1^b + f*y2^b)^(1/b)`. For b=0, length is `exp((1-f)*log(y1) + f*log(y2))`. Both zero-parameter limits and exact endpoints are supported. This implementation deliberately supports monotone interpolation with nonnegative a; extrapolation and negative a are outside this contract. Intermediate transformed values outside float range raise an error.

Stable implementations use `expm1`, `log1p`, log-domain powers, stable logistic branches and weighted log sums where needed. Extreme finite age differences are scaled before subtraction when subtraction would overflow. Saturation at zero or the asymptote is permitted when implied by floating-point range. The new Richards and Schnute functions have explicit parameterizations different from the legacy root-level functions; they are not replacements with identical argument meanings.

## Allometry, reproduction and maturity

| Routine and parameter order | Definition | Domain and interpretation |
|---|---|---|
| `length_weight(length, coefficient, exponent)` | `coefficient * length^exponent` | `length >= 0`, coefficient and exponent positive; output weight |
| `weight_length(weight, coefficient, exponent)` | `(weight/coefficient)^(1/exponent)` | `weight >= 0`, coefficient and exponent positive; inverse of length_weight |
| `allometric_fecundity(size, coefficient, exponent)` | `coefficient * size^exponent` | Nonnegative size, positive coefficient and exponent; expected egg count, not a random integer; size may be length or weight as specified by the coefficient |
| `maturity_logistic(x, x50, slope)` | `1/(1+exp(-slope*(x-x50)))` | Positive slope; x is age or length; slope has reciprocal units of x |
| `maturity_logistic95(x, x50, x95)` | Logistic with slope `log(19)/(x95-x50)` | `x95 > x50`; fractions 0.5 and 0.95 at the supplied points |
| `maturity_knife_edge(x, threshold)` | `0` below threshold, `1` at or above it | Equality belongs to the mature group |

Maturity curves are deterministic fractions. They do not enforce species-specific age or length ranges, or sex/fleet conventions. Apply those restrictions in the calling model.

## Mortality and survival

| Routine and parameter order | Definition | Domain and units |
|---|---|---|
| `mortality_then_tmax(tmax)` | `4.899 * tmax^(-0.916)` | Positive maximum observed age in years; output annual instantaneous natural mortality |
| `mortality_then_growth(k, linf_cm)` | `4.118 * k^0.73 * linf_cm^(-0.33)` | Positive annual growth k and asymptotic length in **centimetres**; output annual instantaneous natural mortality |
| `survival(mortality, dt)` | `exp(-mortality*dt)` | Nonnegative rate and duration with matching time units |
| `mortality_from_survival(probability, dt)` | `-log(probability)/dt` | `0 < probability <= 1`, `dt > 0`; zero survival has no finite inverse rate |
| `longevity_from_mortality(mortality, remaining)` | `-log(remaining)/mortality` | Positive mortality, `0 < remaining < 1`; time to a chosen surviving fraction |

The longevity conversion is an exponential-survival calculation, not an empirical prediction of maximum observed age. The Then estimators return point estimates; residual variance, priors, taxonomic applicability and uncertainty propagation are not supplied by these two scalar functions.

## Length distributions and age–length keys

- `normal_length_probability(lower, upper, mean, sd)` is the probability of `(lower,upper]` for an **untruncated** normal with `mean >= 0` and `sd > 0`. Bounds may be infinite and must satisfy lower < upper. Negative lengths retain normal-distribution mass; callers must include or deliberately omit that mass.
- `lognormal_length_probability(lower, upper, mean, cv)` uses positive **arithmetic mean**, positive CV, and `0 <= lower < upper`. Upper may be positive infinity. Log variance is `log(1+cv^2)` and log mean is `log(mean)-log_variance/2`. CVs so small that log variance underflows are rejected. This avoids confusing median with arithmetic mean.
- `age_length_key(means, spreads, edges, distribution="normal")` returns rows indexed by the supplied age-specific means, columns indexed by adjacent edges. Means and spreads are nonempty, equally sized vectors; edges contain at least two strictly increasing values. Spread is SD for normal and CV for lognormal. Invalid means, spreads or edges reject the whole operation. Supported distribution names are exactly `normal` and `lognormal`.

The key is a nested list in Python, numeric matrix in R and Julia, and `std::vector<std::vector<double>>` in C++. It does not accept an age vector: row order follows the caller's means. Rows sum to one only when edges cover the full support. Partial bin ranges omit tail mass and are **never renormalized**. Both end tails are calculated using survival probabilities to reduce cancellation. Julia uses the erfc implementation in its runtime libm; no CSTAR compiled core or additional Julia package is required.

## Provenance and validation status

The von Bertalanffy growth and length–weight foundations are described in [FAO Section 3: Growth](https://www.fao.org/4/x5685e/x5685e03.htm). Endpoint-anchored Schnute models and their zero-parameter limits are described in [Fisheries New Zealand, Appendix A](https://fs.fish.govt.nz/Doc/17227/2005%20FARs/05_26_FAR.pdf.ashx). The mortality coefficients and centimetre convention are supported by the [USGS publication record for Then and colleagues](https://www.usgs.gov/publications/evaluating-predictive-performance-empirical-estimators-natural-mortality-rate-using). Logistic maturity and length–weight modeling are also illustrated in [this IOTC assessment description](https://iotc.org/sites/default/files/documents/proceedings/2006/wpb/IOTC-2006-WPB-INF06.pdf).

Equations in this file are the precise implementation contract. Generalized logistic/Gompertz curves, scalar allometry and distribution conversions are mathematical definitions; fitted biological validity is not implied. Independent scientific review of the complete module remains pending. Existing legacy headers are unchanged and are not covered by this new module's acceptance claims.

Shared fixtures are generated independently with 70-digit Decimal arithmetic in `reference/generate_life_history_fixtures.py`. Normal reference probabilities integrate a Taylor series rather than calling production distribution functions. Native suites also check inverse identities, model limits, monotonicity, probability sums, invalid domains and a composed growth–maturity–fecundity example. No production implementation is used to generate expected values.

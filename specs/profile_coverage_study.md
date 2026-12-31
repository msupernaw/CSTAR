# Reproducible binomial profile-interval coverage study

This validation study exercises the existing likelihood and adaptive-profile APIs without changing the production library or its 98-routine coverage. The package version remains 0.17.0. Native examples are available in [Python](../examples/profile_coverage.py), [R](../examples/profile_coverage.R), [Julia](../examples/profile_coverage.jl) and [C++](../examples/profile_coverage.cpp), with no new dependencies.

## Model and interval

Consider an independently sampled two-bin age composition with n aged fish and first-bin probability p. The observed first-bin count K is binomial(n,p), equivalently multinomial(K,n-K; p,1-p). This is a small statistical validation model, not a complete fitted stock assessment and not an assertion about dependent or overdispersed age samples.

For observed k, the maximum-likelihood estimate is p_hat=k/n, including the physical endpoints 0 and 1. The profile has no nuisance parameters, so its refit callback is an exact scalar likelihood evaluation. The library's `multinomial_nll` supplies the full NLL, including the combinatorial constant. The NLL increment at a proposed p is

    delta(k,p) = k*log((k/n)/p) + (n-k)*log(((n-k)/n)/(1-p)).

A zero-count term is zero. At p=0 with k>0, or p=1 with k<n, the cost is positive infinity. At k=0,p=0 or k=n,p=1, delta is zero.

The reported closed likelihood-ratio set is

    {p in [0,1]: delta(k,p) <= 1.920729410347062}.

This is the usual nominal 95% one-parameter asymptotic LR threshold, expressed as an **NLL increment** (half the deviance cutoff). It is not an exact 95% calibration for these finite, discrete samples. The binomial log likelihood is concave in p, so its LR set is an interval; no union or hidden-component assumption is needed for this particular model.

## Numerical construction and physical boundaries

Each example constructs an evaluated profile on the sorted unique grid

    [0, 2^-30, k/n, 1-2^-30, 1]

and calls `refine_profile_interval` with absolute width tolerance 1e-7 and a shared callback budget of 100. Impossible support endpoints retain their positive-infinite costs. The finite outer grid points provide qualified outside points before those structural zeros; no failed point is skipped. Midpoint callbacks are finite exact likelihood evaluations inside (0,1), with `accepted=true`.

When k=0 or k=n, one physical endpoint belongs to the closed LR set. The core correctly reports a grid limit and no root on that side. **The example**, using its known [0,1] support, adds that physical endpoint only after checking its cost is finite and its delta is below the cutoff. It does not clip an estimated crossing, replace a failed refit, or turn an arbitrary grid limit into a confidence bound. Interior crossings must meet their requested bracket width. All returned boundaries are compared with independent high-precision roots within half the numerical width plus 1e-12.

Intervals depend on (n,k,cutoff,tolerance), not the true generating p. Each native example caches that tuple, evaluating 122 distinct observed-data intervals across the six scenarios. It evaluates every possible count, including zero-frequency simulated outcomes, so the exact probability calculation is not truncated to observed Monte Carlo samples. The tested examples use 5374 callback evaluations in total.

## Frozen simulations and independent references

`reference/generate_profile_coverage_fixtures.py` uses only the Python standard library. It generates 10,000 independent samples per scenario by summing n Bernoulli comparisons with `random.Random(seed)`. Seeds 20261231 through 20261236 and scenario order are recorded in `tests/fixtures/profile_coverage_scenarios.csv`. The resulting count histograms are frozen in `profile_coverage_counts.csv`; native examples consume those supplied frequencies and do not generate random numbers or depend on matching RNG implementations across languages.

The generator independently computes all binomial probability masses, LR increments and true coverage using 100-digit Decimal arithmetic and exact integer binomial coefficients. It bisects analytic scalar LR equations for 150 steps to obtain endpoint references; it does not import CSTAR or replay its adaptive solver. True probabilities are the declared decimal values 0.05, 0.3 and 0.5. Reference floats are rounded for transport; comparisons allow binary64 arithmetic error.

Fixtures contain six scenarios, 366 scenario/count records and 36 summary reference fields. The native examples independently verify:

- Every interval endpoint against the high-precision roots.
- The full log probability and NLL increment for every possible count.
- Agreement of computed interval membership, LR inequality membership and reference membership.
- Count-frequency accounting, nonnegative frequencies and total binomial probability mass one.
- Observed coverage, exact model coverage and Monte Carlo standard error against independent summaries.

Let q be the exact model probability that the interval contains the true p. Exact coverage enumerates all possible samples:

    q = sum over k of BinomialProbability(k;n,p) * I(delta(k,p) <= cutoff).

Observed coverage is the fraction of the 10,000 supplied simulated samples whose interval contains the true p. The reported Monte Carlo standard error is sqrt(q*(1-q)/10000), using exact q rather than assuming q=0.95. It measures simulation variability, not endpoint error or uncertainty about a real stock parameter. The regression tests compare fixed reference values; they do not require random coverage estimates to fall near 95%.

## Results

| n | True p | Simulated coverage | Exact model coverage | Monte Carlo SE |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 0.05 | 0.9833 | 0.984098474 | 0.001251 |
| 20 | 0.30 | 0.9515 | 0.947372051 | 0.002233 |
| 20 | 0.50 | 0.9554 | 0.958610535 | 0.001992 |
| 100 | 0.05 | 0.9341 | 0.934730497 | 0.002470 |
| 100 | 0.30 | 0.9505 | 0.950180171 | 0.002176 |
| 100 | 0.50 | 0.9467 | 0.943112066 | 0.002316 |

These exact finite-sample results show that numerical endpoint accuracy does not establish nominal statistical coverage. Discreteness and sparse counts can produce either overcoverage or undercoverage. This study does not recalibrate the cutoff, recommend a universal replacement, or establish validity for other likelihoods, nuisance optimizers, dependence, misspecification or boundary asymptotics.

## Running and future work

From the repository root:

```sh
PYTHONPATH=packages/python python3 examples/profile_coverage.py
Rscript examples/profile_coverage.R
julia --startup-file=no --project=packages/julia examples/profile_coverage.jl
cmake -S packages/cpp -B build/cpp
cmake --build build/cpp --target profile_coverage_example
build/cpp/profile_coverage_example tests/fixtures
```

All four examples are included in their native regression suites. The fixture generator can replay the recorded experiments independently; native test runs require neither network access nor simulation dependencies.

Larger stock-assessment simulation/estimation loops, nuisance-fit failure accounting, dependence/overdispersion, data-calibrated cutoffs, full confidence-set coverage and operating-model feedback remain separate work. Independent scientific review and broad platform verification remain pending.

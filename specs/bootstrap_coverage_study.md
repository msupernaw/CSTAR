# Parametric bootstrap coverage and failure accounting

This study extends the [likelihood-ratio coverage benchmark](profile_coverage_study.md) using the same six two-bin composition scenarios and the same frozen 10,000 outer datasets per scenario. It exercises `bootstrap_interval` in C++, R, Julia and Python without external optimization or simulation dependencies in the libraries.

## Parametric resampling and refitting

For an observed binomial sample K=k of size n, fit p_hat=k/n. Generate B=1999 bootstrap datasets independently from Binomial(n,p_hat), then refit each dataset with the analytic constrained MLE p_hat_star=K_star/n. This is a **parametric** bootstrap of the fitted binomial model, not resampling the observed fish individually. The original and bootstrap fits check their finite full multinomial likelihood and box-constrained first-order conditions; boundary fits are valid successes.

`reference/generate_bootstrap_coverage_fixtures.py` uses standard-library `random.Random` with seed `20270101 + 1000*n + k`. It simulates n Bernoulli comparisons per bootstrap dataset. Inputs are recorded in `bootstrap_binomial_meta.csv` and nonzero histogram frequencies in `bootstrap_binomial_draws.csv`. Native examples consume the supplied bootstrap counts and do not generate random numbers or use matching cross-language RNGs.

There are 122 distinct observed datasets (all k for n=20 and n=100), each with 1999 supplied bootstrap fits: 243878 replicate estimates in total. Histograms save storage, and identical count datasets share their deterministic analytic refit. The two interval methods reuse the same bootstrap estimates; fitting is not counted twice. Interval construction never uses the true generating p. All possible outer counts are included, including those not observed in the finite outer simulations.

Every bootstrap fit succeeds in this closed-form model. Counts k=0 and k=n produce degenerate bootstrap distributions at the boundary. Those datasets and zero-width intervals remain in all coverage calculations; they are not dropped as optimizer failures. This behavior is scientifically important in sparse scenarios.

## Finite and limiting bootstrap intervals

The finite-B intervals use the native summary routine's type-7 percentile or basic endpoints. Independent 100-digit Decimal references compute weighted order statistics directly from histogram frequencies, along with means, bias, sample SD and bias Monte Carlo SE. They do not import CSTAR.

For comparison, the exact limiting bootstrap distribution is Binomial(n,k/n). Each native example independently enumerates that distribution using its full multinomial likelihood, verifies mass one, mean k/n and variance (k/n)*(1-k/n)/n, and obtains discrete inverse-CDF quantiles at alpha=0.025 and 1-alpha. These give the limiting percentile interval, or its basic reflection about k/n. The generator independently computes the same limiting quantiles with Decimal probability masses and exact integer binomial coefficients.

Limiting inverse-CDF quantiles and finite-B linear sample quantiles are distinct constructions. No interpolation is imposed on the exact discrete CDF. Basic endpoints can be outside [0,1]; neither the examples nor the core clip them.

Fixtures contain 122 dataset metadata rows, 2885 nonzero bootstrap histogram cells, 244 method reports, 732 method/scenario/count coverage decisions and 108 summary fields. All finite and limiting endpoints, bootstrap moments, membership decisions and coverage summaries are checked across languages.

## Three sources of uncertainty

The report separates these quantities:

1. **Finite-B conditional coverage:** enumerate all possible outer K under the true p, using the frozen finite bootstrap ensemble associated with each k. This is exact model coverage conditional on those inner ensembles, up to high-precision numerical arithmetic. It is not coverage averaged over repeatedly regenerated bootstrap ensembles.
2. **Limiting-bootstrap coverage:** enumerate all possible outer K using the exact Binomial(n,k/n) bootstrap quantiles. This removes inner Monte Carlo variation, but retains discreteness and the chosen interval method's statistical limitations.
3. **Observed outer coverage and its Monte Carlo SE:** count coverage among the same 10,000 supplied outer datasets as the LR benchmark. Given the frozen inner ensembles, its standard error is sqrt(q_B*(1-q_B)/10000), with q_B the conditional coverage above.

`bootstrap_interval` also reports the bootstrap bias estimate and `bias_mc_standard_error` for each observed dataset. That MC SE pertains to the bootstrap mean/bias, **not** its endpoints. The study reports the outer-frequency-weighted mean estimated bias, but does not mislabel that average as a Monte Carlo SE or as a bias-corrected estimator. Inner endpoint Monte Carlo uncertainty is not estimated by the bias MC SE.

Native membership tests use an absolute 1e-12 allowance for closed-boundary floating-point roundoff. Every decision is checked against the independent exact count-space reference. The generator verifies that any nonzero endpoint-to-true-p separation in these fixtures exceeds 1e-8, so this guard only resolves exact-boundary representation differences; it does not repair coverage by widening genuinely separate endpoints. The returned interval endpoints are unchanged.

## Results

The following are model coverage probabilities, not the noisy outer estimates:

| n | True p | Finite-B percentile | Limiting percentile | Finite-B basic | Limiting basic | LR |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 0.05 | 0.641185 | 0.638940 | 0.641185 | 0.641185 | 0.984098 |
| 20 | 0.30 | 0.947372 | 0.947372 | 0.947372 | 0.947372 | 0.947372 |
| 20 | 0.50 | 0.958611 | 0.958611 | 0.958611 | 0.958611 | 0.958611 |
| 100 | 0.05 | 0.958645 | 0.958645 | 0.880273 | 0.880273 | 0.934730 |
| 100 | 0.30 | 0.950180 | 0.950180 | 0.950180 | 0.958670 | 0.950180 |
| 100 | 0.50 | 0.943112 | 0.964800 | 0.943112 | 0.943112 | 0.943112 |

The n=20,p=0.05 case exposes a boundary degeneracy: zero-count observed samples fit p_hat=0 and all their bootstrap samples also contain zero first-bin observations. The resulting interval [0,0] misses the positive true p. More bootstrap replicates cannot repair that modeling/interval issue. In other scenarios percentile and basic intervals differ substantially; neither is a universal improvement over LR intervals. Discrete quantile changes can also make finite-B conditional coverage differ appreciably from its limiting value.

These findings apply to this deliberately small independent-binomial model. They do not establish calibration for stock-assessment nuisance optimizers, overdispersion, dependence, misspecification or other resampling designs. No cutoff recalibration, automatic method choice, BCa, bootstrap-t, support clipping or replacement interval is introduced.

## Failure accounting and integration

Each report retains attempted/successful/failed counts, raw acceptance flags, estimated bias, sample SE and bias MC SE. Separate **injected** failure checks replace one supplied estimate with a rejected missing value, requiring a `partial` report with one failure. An all-rejected set must return `insufficient_success` with no interval. These are accounting tests, not claims of natural numerical failures in an analytic MLE; they never enter the reported coverage values. Actual optimizer failures in larger studies must retain backend diagnostics and may cause outcome-dependent selection.

The four examples are part of their native regression suites. Run from the repository root:

```sh
PYTHONPATH=packages/python python3 examples/bootstrap_coverage.py
Rscript examples/bootstrap_coverage.R
julia --startup-file=no --project=packages/julia examples/bootstrap_coverage.jl
cmake -S packages/cpp -B build/cpp
cmake --build build/cpp --target bootstrap_coverage_example
build/cpp/bootstrap_coverage_example tests/fixtures
```

The package remains optimizer-free. Larger parametric simulation/refitting loops, numerical-optimizer failure rates, studentized or calibrated methods, endpoint Monte Carlo diagnostics, correlated/overdispersed data and independent scientific review remain future work.

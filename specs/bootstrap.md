# Supplied-fit bootstrap interval summaries

Specification 0.18.0 adds one independent native routine per language:

    bootstrap_interval(estimate, replicate_estimates, accepted,
                       confidence=0.95, method="percentile")

C++ uses `<cstar/bootstrap.hpp>`, namespace `cstar::bootstrap`, and returns `BootstrapInterval`. Other packages export the same routine name. Each package now exposes 99 routines. No optimizer, random-number generator, array package or other production dependency is added.

## Inputs and responsibilities

The original estimate is a finite real scalar. Replicate estimates and acceptance flags are matched, nonempty vectors, with at most 2147483647 entries. Finite signed replicate estimates are allowed whether accepted or rejected. A rejected missing estimate may use IEEE NaN (also `NA_real_` in R); accepted missing estimates are errors. Positive and negative infinity are always errors, including for rejected replicates. Dynamic languages reject Boolean estimates, non-Boolean flags, missing flags, complex inputs and incompatible dimensions. Scalars are not broadcast or recycled.

Confidence is a finite scalar strictly between zero and one. Method is exactly `percentile` or `basic`. All estimates must use the same ordered scalar parameter, units and coordinate system. There is no implicit bound, transformation, clipping, weighting or studentization.

The caller owns the original fit, sampling model, bootstrap dataset generation, refitting procedure and convergence qualification. This routine only summarizes supplied fits; it does not infer acceptance from finite values or backend success and does not call an optimizer. Parametric, nonparametric and other resampling designs are not distinguished automatically. The examples below explicitly use a parametric design.

## Statistics and quantiles

Let theta_hat be the original estimate and x[1:B] the **accepted** replicate estimates, preserving their original order in the result. Let mean_star be their arithmetic mean. If B>=1, report

    bootstrap_mean = mean_star
    bias = mean_star - theta_hat.

If B>=2, report

    standard_error = sqrt(sum((x[i]-mean_star)^2)/(B-1))
    bias_mc_standard_error = standard_error / sqrt(B).

The standard error is the sample SD of the bootstrap estimates, not the standard error of their mean. The second quantity estimates Monte Carlo variation in the bootstrap mean/bias when these accepted draws are independent and identically distributed. It does not estimate quantile error, statistical coverage error, original parameter uncertainty beyond the bootstrap SE, or Monte Carlo error under correlated resampling.

Quantiles use linear interpolation at h=(B-1)*p on the sorted estimates, the usual type-7 convention. With alpha=(1-confidence)/2, calculate Q_alpha and Q_(1-alpha). Computationally both tails are evaluated at the same h=(B-1)*alpha, using ascending and descending samples; this avoids losing a tiny upper-tail distance through `1-alpha` subtraction. Rounding can differ from another implementation of the same interpolation convention.

Intervals are

    percentile: [Q_alpha, Q_(1-alpha)]
    basic:      [2*theta_hat-Q_(1-alpha), 2*theta_hat-Q_alpha].

The basic method is a reflected/recentered interval; it is not a BCa interval. Its endpoints are **not clipped** to physical bounds and can be outside parameter support. Degenerate accepted samples give zero SE and identical endpoints; they are retained, not treated as failed fits. B<2 gives no interval or sample SE, even though a single accepted replicate can supply a mean and bias.

Means and sample SDs use magnitude scaling and compensated sums to avoid unnecessary overflow and preserve small-scale variation. Quantile interpolation uses convex combinations. Basic reflection uses theta_hat+(theta_hat-Q) to avoid overflowing `2*theta_hat` when the final answer is representable. If any required numeric output is nonfinite, the routine raises a native error rather than fabricating an interval. Finite inputs alone do not guarantee representable bias or SD.

## Result

The dictionary, R list, Julia named tuple or C++ struct has 17 fields:

| Field | Meaning |
| --- | --- |
| estimate | Original finite estimate |
| replicate_estimates, accepted | Independent copies of raw inputs, including rejected/missing entries |
| successful_estimates | Fresh vector of accepted estimates in input order |
| attempted, successful, failed | Counts; attempted = successful + failed |
| confidence, method | Validated controls |
| bootstrap_mean, bias | Available when successful >=1 |
| standard_error, bias_mc_standard_error | Available when successful >=2 |
| lower, upper | Interval endpoints when successful >=2 |
| status | ok, partial or insufficient_success |
| usable | Whether at least two accepted fits permit numerical summaries |

Unavailable statistics use `None`, `NULL`, `nothing` and `std::nullopt`. Status is `ok` only with at least two successes and no failures; `partial` means at least two successes with one or more rejected fits; otherwise it is `insufficient_success`. No failures are silently removed from the counts or raw arrays. A partial interval summarizes the accepted subset and may be distorted by outcome-dependent failures. `usable` is a computational flag, not a claim that failure-conditioned intervals have the requested confidence coverage.

These are scalar summaries, not simultaneous multi-parameter regions. Choose the parameter scale deliberately: bias, SE and basic intervals depend on coordinates, and finite-sample interpolated quantiles need not commute with nonlinear transformations. There is no automatic bias adjustment, retry policy, failure threshold, original-fit convergence check, confidence calibration or method recommendation.

## Independent checks and examples

`reference/generate_bootstrap_fixtures.py` computes sample statistics and quantiles with 800-digit Decimal arithmetic independently of the production routines. It supplies 31 cases (18 valid reports and 13 domain/output rejections), with 306 expected fields. Cases cover both methods, multiple confidence levels, two/single/no successes, rejected outliers and missing values, partial samples, degenerate distributions, tiny/large finite scales and unrepresentable outputs.

Native properties check permutation invariance, translation, sign reversal/rescaling, output independence and strict type errors. R additionally compares the finite quantile convention to `stats::quantile(type=7)`. A test-only transport workaround parses extremely small scientific-reference mantissas separately on the current R host; this does not change library input handling.

The [parametric bootstrap coverage study](bootstrap_coverage_study.md) uses frozen binomial datasets, analytic constrained refits, exact limiting-bootstrap distributions and independent finite-sample coverage. It compares both methods with likelihood-ratio intervals and explicitly preserves degenerate boundary cases. Injected failure-accounting demonstrations are separate from the coverage estimates. The native production routine never generates random draws or depends on those example models.

Independent scientific review, broad platform verification and larger stock-assessment calibration remain pending.

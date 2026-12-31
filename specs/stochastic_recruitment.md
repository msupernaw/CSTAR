# Stochastic recruitment deviations

Scientific specification 0.12.0 adds five independently implemented native routines per language. C++ uses `<cstar/stochastic_recruitment.hpp>` and namespace `cstar::stochastic_recruitment`; R, Julia and Python export the same names directly. The deterministic stock–recruitment routines remain unchanged.

All paths use supplied standard normal innovations; no routine draws random numbers, changes an RNG state, estimates parameters, imposes a sum-to-zero constraint or chooses a spawning-stock/recruitment lag. Arrays are ordered annual sequences, with time t=1 referring to the first returned element, irrespective of language indexing. Empty sequences are rejected. All results use fresh arrays.

## Process and initialization

`recruitment_deviation_path(innovations, sigma, rho=0, initialization="stationary", initial=0)` returns an AR(1) Gaussian log-deviation path. The scalar **sigma is innovation SD**, not stationary marginal SD. Sigma must be finite and nonnegative; rho must be finite and strictly between -1 and 1. Negative autocorrelation is allowed. Rho=0 gives independent deviations without requiring another model name.

For t>=2:

    e[t] = rho*e[t-1] + sigma*z[t],  z[t] independently N(0,1)

Initialization is exactly one of:

- `"stationary"`: e[1]=sigma/sqrt(1-rho^2)*z[1]. Marginal mean is zero and variance is v=sigma^2/(1-rho^2) for every time. `initial` must equal zero so it cannot be silently ignored; it is not an additional sampled deviation.
- `"conditional"`: `initial` is the fixed, supplied previous deviation e[0], outside the returned sequence. The first sample is e[1]=rho*initial+sigma*z[1]. For t>=1, marginal mean conditional on that fixed initial value is mu[t]=rho^t*initial, and marginal variance is v[t]=sigma^2*sum(rho^(2*j), j=0..t-1). The initial value is not penalized as another random observation.

These stationary variance and correlation conventions follow the standard [AR(1) model](https://online.stat.psu.edu/stat510/Lesson01). The denominator is evaluated as (1-rho)*(1+rho) to reduce near-boundary cancellation. This version excludes unit-root and nonstationary rho values even under conditional initialization.

Sigma zero is supported for simulation: stationary deviations are zero; conditional deviations decay deterministically from the fixed initial value. Supplied innovations must still be finite, although they then have no effect on the deviations. Positive sigma values can produce marginal variances that underflow to zero while small deviations remain representable; variance metadata reflects double-precision rounding, not an implicit rejection or change to sigma.

The path is a C++ struct, R list, Julia named tuple or Python dictionary with ten fields:

| Field | Meaning |
|---|---|
| `sigma`, `rho`, `initialization`, `initial` | Validated process parameters |
| `deviations` | e[t] |
| `conditional_means` | Zero for the first stationary draw; otherwise rho times the preceding deviation |
| `innovation_sds` | Stationary marginal SD for the first stationary draw; sigma for every other draw |
| `marginal_means` | mu[t], conditional on the supplied fixed initial value when applicable |
| `marginal_variances` | v[t], using the same initialization convention |
| `standardized_innovations` | Supplied z[t], copied into the result |

The first entry in `innovation_sds` is therefore an initialization-density scale, not the transition SD in stationary mode. Conditional means describe one-step means given the realized preceding deviation; marginal means describe the distribution before the supplied sequence is realized. These are distinct quantities.

## Density and diagnostics

`recruitment_deviation_diagnostics(deviations, sigma, rho=0, initialization="stationary", initial=0)` takes finite signed observed log deviations and requires **sigma>0**. It reconstructs the same path metadata and standardized innovations, and returns three fields: `path`, `nll_by_year`, `total_nll`.

For stationary initialization, the first contribution is the full normal NLL of e[1] with mean zero and SD sigma/sqrt(1-rho^2). All later contributions use mean rho*e[t-1] and SD sigma. For conditional initialization all T returned deviations, including the first one given `initial`, have transition-density contributions. It does not discard the first observed deviation. Constants and scale terms are retained, so a contribution or total can be negative. Signed or positive infinite extreme-tail diagnostics are permitted; NaN is not an intended valid result. Finite inputs must still produce representable path means, SDs and marginal variances.

`recruitment_deviation_nll` has the same arguments and returns `total_nll`. It uses the normal likelihood and stable named-objective summation already specified in earlier modules. The change from standardized innovations to deviations has a triangular Jacobian: NLL(e)=sum NLL(z;0,1)+sum log(innovation_sds). Native tests verify this identity, including the stationary first scale.

These are full densities **on log deviations**, not on recruitment amounts. No recruitment-scale log-Jacobian, observation likelihood, process weight, prior on sigma/rho, or random-effect integration is implicit. If a density on strictly positive recruitment R is wanted with fixed positive baseline and moments, the transformation would add sum(log(R)) to the deviation NLL. This module does not apply that adjustment automatically. A zero baseline produces deterministic zero recruitment rather than a continuous lognormal density. Sigma-zero simulation has no supported continuous Gaussian density; both density routines reject it.

## Explicit mean/median scaling

`apply_recruitment_deviations(baseline, deviations, marginal_means, marginal_variances, parameterization="mean")` maps matched nonempty vectors to recruitment amounts. Baselines and variances are finite and nonnegative; deviations and means are finite signed reals. All four vectors are supplied explicitly. Parameterization is exactly `"mean"` or `"median"`.

For Gaussian e[t] with supplied mean mu[t] and variance v[t]:

    mean:   R[t] = baseline[t] * exp(e[t]-mu[t]-v[t]/2)
    median: R[t] = baseline[t] * exp(e[t]-mu[t])

For a fixed supplied baseline, the first convention preserves its arithmetic mean and the second its median under the specified Gaussian marginal distribution. This is the mathematical lognormal adjustment; it is not a fitted-deviation shrinkage correction, time-varying bias-adjustment ramp, or reproduction of a particular assessment package's estimation penalty. Fisheries recruitment mean-bias adjustment is discussed in the [Stock Synthesis manual, appendix A](https://repository.library.noaa.gov/view/noaa/23884/noaa_23884_DS1.pdf).

Every zero baseline returns zero after validating all inputs. Exact deterministic centering returns the original baseline without log/exp rounding. Other products are evaluated jointly in log space, permitting a small baseline to offset a large positive deviation without overflowing an intermediate multiplier. Finite recruitment outputs are required; underflow to zero is allowed. Scaling never requires a separately representable multiplier. Supplied means and variances are mathematical inputs, not estimated or inferred from the realized sample.

`stochastic_recruitment(baseline, innovations, sigma, rho=0, initialization="stationary", initial=0, parameterization="mean")` combines path construction and scaling using the path's marginal moments. It returns four fields: `baseline`, `parameterization`, `path`, `recruitment`. Baseline length must match the supplied innovation sequence. There is no implicit recycling of a scalar baseline.

Under conditional initialization the helper centers by mu[t]=rho^t*initial. Its baseline is therefore the desired marginal mean (or median) **conditional on the fixed initial value**, not automatically the unconditional stock–recruit reference curve. For a forecast meant to retain a previous shock from a stationary mean-corrected model with reference B and stationary variance v_stationary, choose the conditional-mean baseline B*exp(mu[t]+(v[t]-v_stationary)/2); the mean-parameterized helper then reproduces B*exp(e[t]-v_stationary/2). Users must select the baseline interpretation rather than silently switching between marginal and one-step conditional corrections.

Mean-preservation statements assume the baseline and supplied marginal moments are fixed. With a stock-dependent baseline correlated with the AR state, these formulas alone do not imply that recruitment's conditional expectation given the entire stock history equals that baseline. This version deliberately accepts explicit baseline sequences and leaves feedback, lags and forecast conditioning to a separately specified annual model.

## Domains and numerical behavior

Non-finite inputs, logical values, invalid modes, dimensions and empty sequences are errors. Simulation sigma may be zero; density sigma must be strictly positive. Every path SD and marginal variance must be representable and finite. Simulation also rejects arithmetic overflow in a transition, even if a different arbitrary-precision evaluation order could rescue a mathematical result. Conditional variance is updated recursively and checked at each horizon. Rounded tiny marginal variances may be zero. Recruitment scaling uses a scaled compensated log sum and rejects positive output overflow; a very negative log sum may legitimately give zero.

No uncertainty or distributional guarantee follows from an arbitrary finite user-supplied innovation vector alone. The Gaussian distribution statements apply when those innovations are independent standard normal draws. Using common stored draws ensures reproducible examples across languages without asserting identical RNG implementations.

## Verification and integration

`reference/generate_stochastic_recruitment_fixtures.py` independently computes closed-form AR sums and horizon variance sums, rather than the production recursion, with 800-digit Decimal arithmetic. Gaussian density and lognormal scaling references include 30 path/domain cases with 221 result fields, 32 density/domain cases with 204 diagnostic fields, and 21 standalone scaling cases. Coverage includes both initialization modes, positive/negative/zero rho, sigma zero, tiny sigma, zero baselines, large scale offsets, density infinities and invalid domains.

Native properties check innovation recovery, rho-zero independence, density constants/Jacobians, mean/median equivalence, amount scaling, deterministic sigma-zero behavior, explicit conditional centering and fresh outputs. Comparisons use absolute tolerance 1e-12 plus relative 1e-12 for path deviations and means; absolute 1e-323 plus relative 1e-12 for amounts, SDs and variances; and absolute 1e-10 plus relative 1e-12 for density terms and inferred diagnostic innovations.

All four `examples/stochastic_recruitment` programs read the same five standard normal draws already stored in `examples/data/observation_draws.csv`. They compare independent and stationary AR(1) recruitment with innovation sigma=0.3, rho=0.6 and fixed arithmetic-mean baseline 500. AR recruitments are passed to the existing two-fleet five-year population projection as **next annual boundary** recruitment. Assertions verify recovered innovations, per-age mortality accounting and annual recruitment balance. The process NLL is returned as a named objective contribution, distinct from an observation likelihood. Five sample recruitments are not expected to average exactly 500.

Package version 0.12.0 exposes 86 routines per language. Independent scientific review remains pending. Time-varying process parameters, fitted bias adjustments, recruitment-feedback models, missing-year integration, random-effect fitting and forecast/observation uncertainty workflows remain subsequent work.

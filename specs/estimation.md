# Parameter transforms and named objectives

Scientific specification 0.11.0 adds seven independent native routines in C++, R, Julia and Python. C++ uses `<cstar/estimation.hpp>` and namespace `cstar::estimation`; the other languages export the same names directly. Scalar parameters are finite double-precision real values unless an objective contribution explicitly permits positive infinity. Inputs are not recycled, broadcast or mutated.

## Positive parameters

`positive_transform(unconstrained)` maps u to x=exp(u). It requires a finite, strictly positive representable output. Overflow and underflow to zero are errors; representable subnormal positive values are allowed. This is an open positivity constraint, without a floor, epsilon or offset.

`inverse_positive_transform(value)` returns log(x) for finite x>0. Zero, negative and infinite values are errors.

`positive_log_jacobian(unconstrained)` returns log|dx/du|=u. It validates the input independently and does not evaluate exp(u), so it remains available when the rounded forward transform would overflow or underflow.

## Bounded parameters

`bounded_transform(unconstrained, lower, upper)` maps a finite u to:

    s(u) = 1/(1+exp(-u))
    x = lower + (upper-lower)*s(u)

Bounds must be finite real scalars with lower<upper. The interval is strictly open. Numerically, the implementation evaluates the nearer logistic tail and anchors the result to the nearer endpoint. When the width overflows, a convex combination avoids explicitly forming the width. A result rounded exactly onto an endpoint is an error, not a silently clipped parameter. Adjacent floating-point bounds with no representable interior therefore cannot be transformed successfully. Which endpoint becomes unrepresentable depends on the bounds; no fixed universal cutoff on u is imposed.

`inverse_bounded_transform(value, lower, upper)` returns:

    log(value-lower) - log(upper-value)

The value must be finite and strictly inside the bounds. Log distances are calculated without requiring a representable full-width difference; wide intervals such as (-1e308,1e308) are supported. Endpoints never produce infinite unconstrained values: they are rejected.

`bounded_log_jacobian(unconstrained, lower, upper)` returns the log absolute forward derivative:

    log(upper-lower) + log(s(u)) + log(1-s(u))
    = log(upper-lower) - abs(u) - 2*log1p(exp(-abs(u)))

It uses the same finite bounds but does not require the rounded forward parameter to be representable inside the interval. Very large finite u therefore has a finite mathematical log Jacobian even when `bounded_transform` rejects the rounded endpoint. These are scalar increasing transforms, consistent with the standard [constraint-transform formulas](https://mc-stan.org/docs/reference-manual/variable-transforms.html).

Round trips are accurate over ordinary representable interiors, rather than guaranteed bitwise identities. Subnormal rounding and endpoint saturation can lose information. No simplex, ordered-vector, covariance-matrix, one-sided offset or automatic-differentiation transform is included in this version.

## Jacobians and estimation targets

An ordinary maximum-likelihood fit may reparameterize x=f(u) and minimize NLL(f(u)) without adding a transform Jacobian. A transformed probability density on u is a different target and may require a change-of-variables term. When appropriate for that density, the NLL adjustment is **minus** the log absolute forward Jacobian, added explicitly as a named contribution. The [Stan optimization documentation](https://mc-stan.org/docs/2_40/reference-manual/optimization.html) explains the corresponding distinction between constrained-space and transformed-space modes.

The helpers never choose a target, insert priors, add Jacobians or apply statistical penalties. In particular, objective assembly does not add a Jacobian merely because a transform helper was called.

## Named objective accounting

`assemble_objective(names, contributions, weights=default)` returns an ordered accounting result. Names must form a nonempty sequence of nonempty, unique strings. They are preserved exactly, including case and whitespace, with no automatic trimming or sorting. Contributions are a matched vector of signed finite real values or explicit +Inf. Negative density NLLs are valid. NaN, missing values and -Inf are errors, even when a weight is zero.

Weights default to one. Supplied weights must be matched, finite and nonnegative. No automatic scaling, normalization or effective-sample-size weighting occurs. Zero weight explicitly disables a valid contribution: in particular 0*(+Inf) is defined here as zero. Every finite input contribution must produce a finite weighted product; overflowing individual weighted products are errors. A positive weight on explicit +Inf produces +Inf.

The result has five fields, as a C++ struct, R list, Julia named tuple or Python dictionary:

| Field | Meaning |
|---|---|
| `names` | Ordered, unique labels |
| `contributions` | Raw contributions, retaining any supplied full constants |
| `weights` | Explicit weights or ones |
| `weighted_contributions` | Contribution times weight, using the zero-weight rule |
| `total` | Sum of weighted contributions |

Finite totals use maximum scaling and compensated summation to avoid avoidable intermediate overflow and preserve ordinary cancellation. An explicit active infinite term gives +Inf total after all inputs/products have been validated. A positive overflow of the final finite-term sum gives +Inf as an unrepresentable objective cost. A negative overflow is an error, and NaN is never an intended valid result. Extreme dynamic ranges can underflow scaled terms; exact arbitrary-precision accounting is not promised. An empty objective is rejected rather than silently returning zero.

In Python, omitted weights or `None` means defaults; R uses omitted weights or `NULL`, and Julia uses omitted weights or `nothing`. C++ provides separate two- and three-argument overloads. An explicitly empty numeric weight vector is invalid in every language. R and Julia use vector arguments; Python and C++ use explicit sequences rather than treating a scalar string as a list of characters.

All result arrays are fresh. This routine accounts for scalar contributions already evaluated by the caller: it does not evaluate callbacks, catch biological domain errors, silently replace failed model evaluations with infinity, or claim that a weighted objective is an unmodified likelihood. A caller can include separately identified prior/penalty terms if those are part of the intended target.

## Synthetic fitting example

The four `examples/estimation` programs fit the same small model from `tests/fixtures/estimation_recovery.csv`. True ages 2 and 4 each start with 100 fish, total mortality is 0.2, and a numbers survey occurs at time 0.5. Logistic selectivity has fixed slope log(3), an unknown midpoint constrained to (0.5,5.5), and unknown positive catchability. A symmetric 10% ageing-error matrix maps true-age sample probabilities to the two observed bins.

Known catchability 0.02 and midpoint 3 give true-age proportions (0.25,0.75), observed-bin proportions (0.3,0.7), and survey index 0.02*100*exp(-0.1). A fixed index SD of 0.1 and counts (60,140) provide a **noiseless recovery benchmark**. The composition is an integer sample exactly matching its mean, not a random data realization or an uncertainty study.

Each objective evaluates the existing survey prediction, observed-age composition, full normal NLL and full multinomial NLL. It assembles the two unweighted terms under `survey_index` and `age_composition`, without a transform Jacobian. A nested bounded golden-section search in the two unconstrained coordinates is example-local code, not a public general-purpose optimizer or proof of global convergence. The selected search brackets contain the known solution; the example asserts catchability error below 1e-7, midpoint error below 1e-5, objective agreement with the known solution below 1e-9, and a worse objective at two perturbed parameter values. It reports evaluations and both named contributions.

## Verification and remaining scope

`reference/generate_estimation_fixtures.py` uses independent 800-digit Decimal arithmetic for 101 transform/domain cases, 26 objective cases and the synthetic data. Tests exercise wide bounds, near-boundary inverses, underflow/overflow, signed cancellation, explicit infinite costs, zero weights, full result fields and rejection domains. Native identity tests check round trips, finite-difference log Jacobians and fresh result arrays. The immediately adjacent interior float below one is constructed natively for its inverse check, avoiding decimal-reader differences at that boundary. Every native regression runner also exercises synthetic recovery.

Shared scalar and objective references use absolute tolerance 1e-323 plus relative 1e-12; finite-difference log Jacobian checks use absolute 1e-8 plus relative 1e-12. Ordinary identity checks use the existing observation tolerance. Package version 0.11.0 exposes 81 routines per language. Independent scientific review remains pending.

General optimizer adapters, convergence diagnostics, gradients, automatic differentiation, parameter schemas, priors/penalty libraries, stochastic recruitment, uncertainty estimates and larger fitted assessment examples require subsequent work.

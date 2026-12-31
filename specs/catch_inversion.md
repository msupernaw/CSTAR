# Fixed-abundance catch inversion — specification 0.7.0

Three native routines calculate forward catches, generate catch curves, and invert a total catch target for one fishing scale with fixed fleet proportions. They use the existing competing-hazard Baranov equations. This is a **single interval with supplied starting abundance**, not an equilibrium or per-recruit catch calculation. Abundance, natural mortality, weights, fleet mix and selectivity are held fixed while the solver varies fishing intensity.

## Inputs, units and fleet structure

Every function begins with `(numbers, natural, selectivity, fleet_shares, weights, ...)`.

- numbers is a nonempty age vector of finite nonnegative starting abundance, including fractional expected counts.
- natural and weights are matched finite nonnegative age vectors. Weight is mass per fish, in a consistent explicit unit. For a numbers target with irrelevant biomass units, callers may supply unit weights, but no weights are inferred automatically.
- selectivity is a finite nonnegative fleet-by-age matrix with at least one fleet and the same age count. Raw relative selectivity may exceed one; no normalization is implicit.
- fleet_shares is a matching nonnegative fleet vector summing to one within absolute tolerance 1e-12. Shares are never silently rescaled.
- For fishing scale f, `F[j,a] = f*fleet_shares[j]*selectivity[j,a]`; `Z[a] = M[a]+sum_j F[j,a]`. The scale is not necessarily total fishing mortality at a particular age.
- dt is a finite nonnegative duration, default one, in time units reciprocal to M and F. All rates and weights are constant over the interval. There is no ageing, recruitment, movement or within-interval growth in these calculations.
- Fleet proportions describe mortality-rate scales, **not catch allocations**. Actual fleet catch shares depend on selectivity, abundance and, for biomass, weights. A single total catch observation is not used to infer several independent fleet rates.

Python/R/Julia numeric inputs must be real and not logical/complex. C++ uses ordinary conversions to double. Arrays must have matching dimensions, without recycling or implicit broadcasting. Invalid domains, unrepresentable hazard totals and unrepresentable requested outputs raise native errors. Parameters are validated even for zero abundance, zero duration or zero weights. Inputs are not mutated.

The model inherits lethal-removal and common age-weight assumptions from `population.md`; it does not separate encounters, retained catch or discards. Both M and F act continuously and simultaneously over dt.

## Forward catch and curve APIs

`catch_at_fishing_level(numbers, natural, selectivity, fleet_shares, weights, fishing_level, dt=1)` evaluates nonnegative finite fishing_level. Per fleet and age,
`C[j,a] = N[a]*(F[j,a]/Z[a])*(1-exp(-Z[a]*dt))`.
When Z=0, its fleet F is zero and catch is zero. Zero N, F or duration likewise yields zero after input validation. Natural deaths replace fleet F by M. Survivors are `N[a]*exp(-Z[a]*dt)`.

The result contains:

| Field | Meaning / shape |
|---|---|
| `fishing_level`, `dt` | Supplied scale and duration |
| `numbers_at_start` | Copy of supplied abundance |
| `fishing_mortality` | Fleet-by-age F matrix |
| `total_mortality` | Age vector Z |
| `survivors`, `natural_deaths` | Age vectors over the interval |
| `catch_numbers`, `catch_biomass` | Fleet-by-age catches; biomass mathematically multiplies by weight[a] |
| `fleet_catch_numbers`, `fleet_catch_biomass` | Age sums for each fleet |
| `total_catch_numbers`, `total_catch_biomass` | Sums over fleets and ages |

The accounting identity is `N[a]=survivors[a]+natural_deaths[a]+sum_j catch_numbers[j,a]`, to numerical tolerance. Catch fractions reuse native population kernels; logarithmic products and sums preserve representable totals when intermediate counts or rates would otherwise underflow. Per-cell catch counts and natural deaths are bounded by N to avoid tiny rounding overshoots. Aggregates are computed in log space and can differ from sums of already rounded cells by roundoff or subnormal rounding. Final underflow is allowed.

`catch_curve(numbers, natural, selectivity, fleet_shares, weights, fishing_levels, dt=1)` evaluates a nonempty nonnegative finite grid, preserving order and duplicate entries. Outputs are `fishing_levels`, `total_catch_numbers`, `total_catch_biomass`, `fleet_catch_numbers`, and `fleet_catch_biomass`. The two fleet summary matrices have rows=grid entries and columns=fleets. Forward summaries and curves require all returned count and biomass fields to be representable.

## Target solver API

`solve_catch_target(numbers, natural, selectivity, fleet_shares, weights, target, catch_type="numbers", fishing_lower=0, fishing_upper=10, dt=1, catch_tolerance=1e-8, relative_tolerance=1e-10, fishing_tolerance=1e-12, max_iterations=200)`.

catch_type must be exactly `numbers` or `biomass`. target is finite and nonnegative, in numbers or the supplied weight unit. Require finite `0 <= fishing_lower < fishing_upper`, nonnegative catch_tolerance, `0 <= relative_tolerance < 1`, and at least one positive catch tolerance. fishing_tolerance is finite and positive. max_iterations is a positive integer no larger than 2147483647 (integer-valued numeric in R, native integer in Python/Julia, int in C++).

The effective residual tolerance is `catch_tolerance + relative_tolerance*target`; its result must be finite. It can round to zero for an exact-zero target or extreme subnormal settings, in which case an exact numerical match is required. The solver checks **only the requested catch metric's** numerical output range. For example, a numbers target may remain solvable when a full forward summary would overflow in its unrelated biomass fields; all weights and shapes are still validated.

Both bracket endpoints are evaluated. The scalar catch metric is nondecreasing in this fixed-abundance, fixed-mix fishing scale. Valid brackets are solved by bisection; bounds are never automatically expanded. Convergence requires `abs(achieved_catch-target) <= residual_tolerance`. Width termination uses `upper-lower <= fishing_tolerance*max(1,lower,upper)` or a midpoint rounding to an endpoint; this alone does not establish convergence.

## Attainability and identifiability

At positive dt an age is vulnerable if any fleet has both a positive share and positive selectivity there. As the fishing scale tends to infinity, total catch tends to the sum of vulnerable starting abundance, or vulnerable abundance times weight for biomass. Natural mortality affects the finite-scale curve but not this limit. Unselected ages and fleets with zero shares do not contribute. At dt=0, the limit is zero.

The internal limit comparison uses logarithms so that a limit exceeding double range need not be converted to a floating-point output. A positive target is classified as safely above a positive limit only if `log(target)-log(limit)>1e-12`; this conservative margin avoids misclassifying roundoff at the asymptote. A positive target with a structurally zero limit is always impossible, even if a loose residual tolerance would permit zero catch. Near a nonzero limit, classification follows the bounded residual test; it is not a proof of exact mathematical attainability. A target equal to an asymptotic limit may lack any finite exact solution but can sometimes be fitted within tolerance.

If the metric's limit is zero and target is also zero, the requested catch carries no information about fishing scale: all scales fit. Return `non_identifiable` with converged=false, despite zero residual. Examples include no vulnerable fish, zero duration, or all vulnerable weights zero for a biomass target. This distinction is structural; numerical saturation or weak information within a bracket is not a statistical uncertainty analysis.

## Solver results and statuses

Every result returns `fishing_level`, `achieved_catch`, `target`, `catch_type`, signed `residual=achieved_catch-target`, `residual_tolerance`, `iterations`, `evaluations`, `lower`, `upper`, `catch_lower`, `catch_upper`, `converged`, and `status`.

| Status | Meaning |
|---|---|
| `converged` | Endpoint or midpoint met the catch residual tolerance after physical-limit/flatness checks |
| `target_above_limit` | Safely above the vulnerable-population limit, or positive target for a structurally zero catch curve |
| `non_identifiable` | Structurally zero catch curve and zero target; no fishing level is inferred |
| `not_bracketed` | Requested target outside the supplied endpoint catches after tolerance checks |
| `fishing_tolerance` | Bracket became too narrow, or midpoint rounded to an endpoint, before residual convergence |
| `max_iterations` | Bisection budget exhausted without residual convergence |

Endpoint solutions and pre-bisection failures have zero iterations. evaluations counts both endpoints plus each bisection evaluation. On failure return the evaluated bracket endpoint with smaller absolute residual, choosing the lower endpoint on a tie. On midpoint convergence return that point and its enclosing bracket. Physical-limit/flatness checks occur before endpoint tolerance checks. Domain errors raise native errors rather than returning a misleading solver status. Always inspect converged before using fishing_level as an inferred rate.

Python uses dictionaries and nested lists; R named lists and matrices; Julia named tuples and matrices; C++ `CatchAtFishingLevel`, `CatchCurve` and `CatchTargetResult` in namespace `cstar::catch_inversion`. The four implementations reuse numerical kernels within their own language packages and do not depend on a shared C++ implementation.

## Validation and sources

`reference/generate_catch_inversion_fixtures.py` independently evaluates direct Baranov equations with 750-digit Decimal arithmetic. Twelve forward cases provide 156 field comparisons; five curves provide 25 field comparisons; 19 solver cases provide analytic or constructed roots and failure expectations. Cases include multiple fleets, fractional durations, unselected ages, raw selectivity above one, zero active shares, no abundance, zero weights, zero duration, tiny exposure and representable weighted catches with underflowed count fields. A count-target case confirms that unrequested biomass overflow does not block inversion.

Native tests additionally recover known fishing rates in both catch units, reconcile fleet and age catches, compare dt=1 results with annual_population_step, check time-unit scaling, monotonic curves, preserved grid order and duplicates, input nonmutation and invalid domains. Golden forward/curve tolerance is `1e-323 + 1e-12*abs(expected)`; analytic/constructed solver rates are checked within 2e-8 and expected catch within absolute 2e-7 plus relative 1e-12, alongside the actual requested residual test. These are numerical acceptance criteria, not uncertainty in stock inputs.

[FAO's VPA manual](https://www.fao.org/4/x9026e/x9026e04.pdf), section 4.7, discusses numerical solutions of the Baranov equation. The precise fixed-abundance, shared-scale, fleet-mix, duration and solver-diagnostic choices are stated above. This operation is not a fitted assessment, per-recruit yield inversion, or a simultaneous estimator of abundance and independent fleet rates. Independent scientific review remains pending.

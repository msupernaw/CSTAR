# Per-recruit analysis and SPR targets — specification 0.6.0

Five native routines provide equilibrium numbers, fleet-specific lifetime catches/yields, spawning potential ratios and bounded fishing-scale targets. They inherit the one-year age intervals, start-of-year abundance, constant annual mortality, spawning fraction, terminal-group interpretation and fleet-by-age orientation in `population.md`. Biology and fishing remain fixed indefinitely; one recruit enters the first age class at every annual boundary. Results equivalently describe lifetime contribution of a recruit under those assumptions.

These quantities do not estimate stock–recruit parameters, equilibrium recruitment, MSY, F_MSY or a yield-maximizing fishing rate. The caller chooses the SPR target; 0.4 in the examples is illustrative, not a selected management recommendation.

## Equilibrium numbers

`equilibrium_numbers_per_recruit(total, plus_group=true)` takes a nonempty vector of finite nonnegative total mortality rates. Without a plus group,

- `l[0]=1`;
- `l[a]=exp(-sum_{b<a} Z[b])` for subsequent age classes.

With a plus group, replace the last entry by
`l[A-1]=exp(-sum_{b<A-1} Z[b])/(1-exp(-Z[A-1]))`.
For a one-class plus group this is `1/(1-exp(-Z[0]))`, not one. The last Z must be strictly positive for a plus group; an immortal terminal group has no finite equilibrium under unit annual recruitment. Reject it even if earlier survivors would round to zero or terminal maturity is zero. A positive terminal Z so small that its resulting equilibrium numbers overflow is also rejected. A finite truncated model can have all mortalities zero and then l is a vector of ones.

Accumulate log survivorship and use `expm1` for the terminal denominator. Logs retain tiny cohort contributions until the requested outputs are rounded. An equilibrium entry can underflow to zero while its weight-scaled contribution remains representable; weighted outputs retain that contribution in log space. Consequently multiplying already rounded abundance outputs need not recover a weighted output in extreme cases.

## Per-recruit summaries

`per_recruit(natural, fishing, weights, maturity, spawn_time=0, female_fraction=1, plus_group=true)` accepts age-specific natural mortality, a fleet-by-age fishing matrix, and matched weight/maturity vectors. Inputs use the population module's validation: finite nonnegative real values, maturity/female fraction and spawning fraction in [0,1], no recycling, no implicit normalization, and native errors for invalid inputs or unrepresentable requested outputs. Boolean flags follow native contracts. Zero fleets are supported as an explicit 0-by-age matrix in R/Julia or an empty outer list/vector in Python/C++.

For total `Z[a]=M[a]+sum_f F[f,a]`, the output fields are:

| Field | Definition / shape |
|---|---|
| `numbers_per_recruit` | Equilibrium l, by age |
| `total_mortality` | Z, by age |
| `survivors_per_recruit` | `l[a]*exp(-Z[a])`, before ageing |
| `natural_deaths_per_recruit` | `l[a]*(M[a]/Z[a])*(1-exp(-Z[a]))`, with the zero-rate limit |
| `catch_numbers_per_recruit` | Fleet-by-age `l[a]*(F[f,a]/Z[a])*(1-exp(-Z[a]))` |
| `yield_per_recruit` | Fleet-by-age catch numbers mathematically multiplied by weight[a] |
| `fleet_catch_numbers_per_recruit` | Catch numbers summed over ages for each fleet |
| `fleet_yield_per_recruit` | Catch biomass summed over ages for each fleet |
| `total_catch_numbers_per_recruit` | Catch numbers summed over fleets and ages |
| `total_yield_per_recruit` | Catch biomass summed over fleets and ages |
| `biomass_per_recruit` | `sum_a l[a]*weight[a]` at the annual boundary |
| `spawning_biomass_per_recruit` | `sum_a l[a]*exp(-Z[a]*spawn_time)*weight[a]*maturity[a]*female_fraction` |
| `terminal_outflow_per_recruit` | Zero for a plus group; otherwise survivors leaving the terminal age |

Annual catch probabilities reuse the native population kernels at unit abundance and are combined with equilibrium log numbers before rounding. Sums use logarithmic aggregation. Final underflow is allowed; required outputs that overflow raise errors. The number balance per recruit is `sum(natural_deaths_per_recruit)+total_catch_numbers_per_recruit+terminal_outflow_per_recruit=1`, to floating-point tolerance. With a plus group and positive terminal mortality, every recruit eventually dies naturally or is caught.

Ages and terminal biological values have the same meanings as in the annual model. The same per-age weights serve catch, population and spawning biomass. Female fraction is scalar and fixed across ages. No recruitment relationship, age label or sex-specific schedule is inferred.

## Spawning potential ratio and curves

`spawning_potential_ratio(natural, fishing, weights, maturity, spawn_time=0, female_fraction=1, plus_group=true)` computes
`SPR = spawning_biomass_per_recruit(F) / spawning_biomass_per_recruit(F=0)`.
It returns a **fraction** in [0,1], not a percentage. The unfished spawning biomass per recruit must be finite, positive and representable. In particular, an immortal natural-mortality terminal plus group cannot define this baseline even if fishing makes the fished state finite. Zero maturity, zero female fraction, all-zero reproductive weights, or an underflowed unfished spawning baseline cannot define SPR and are rejected.

Ratios use the log spawning quantities after the baseline check. This preserves a ratio when fished absolute spawning biomass rounds to zero but its ratio to a small positive baseline remains representable. Tiny numerical overshoots above one are clamped to one under the model's nonnegative-mortality assumptions.

`spr_curve(natural, selectivity, fleet_shares, fishing_levels, weights, maturity, spawn_time=0, female_fraction=1, plus_group=true)` evaluates a nonempty supplied grid. Selectivity is fleet-by-age, nonnegative and finite, with at least one fleet. Fleet shares are a matching nonnegative vector whose sum is one within absolute tolerance 1e-12. Shares are not silently rescaled. Raw selectivity can exceed one and is not normalized.

For a grid level f, use `F[fleet,a] = f*fleet_shares[fleet]*selectivity[fleet,a]`. Thus f is a **fishing scale for the fixed fleet mix**, not necessarily the sum of age-specific F at any particular age. Grid values must be finite nonnegative; order and duplicates are preserved. Curve outputs are `fishing_levels`, `spr`, `spawning_biomass_per_recruit`, `total_yield_per_recruit`, and `fleet_yield_per_recruit`. The last matrix has rows=grid entries, columns=fleets. Curve evaluation applies the complete per-recruit summary's finite-output requirements.

## Bounded target solver

`solve_spr_target(natural, selectivity, fleet_shares, weights, maturity, target, fishing_lower=0, fishing_upper=10, spawn_time=0, female_fraction=1, plus_group=true, spr_tolerance=1e-10, fishing_tolerance=1e-10, max_iterations=200)` uses the same fixed fleet mix as the curve.

Require `0 < target <= 1`, `0 <= fishing_lower < fishing_upper`, `0 < spr_tolerance < 1`, and positive finite fishing_tolerance. max_iterations is a positive integer at most 2147483647 (an integer-valued numeric scalar in R; native integer types in Python/Julia; an int parameter in C++). All numeric inputs are finite. Model/domain errors raise native errors; they are not mislabeled as solver convergence failures.

SPR is nonincreasing as this nonnegative fishing scale increases. The solver evaluates both supplied endpoints and bisects a valid bracket. It does not expand bounds, search for a YPR maximum, vary fleet shares, or alter the target. A target can lie outside the bracket; it can also be globally unreachable, for example because reproduction before fishing leaves a positive SPR floor. A `not_bracketed` result alone does not establish which situation applies.

Convergence requires `abs(achieved_SPR-target) <= spr_tolerance`. Bracket width and iteration limits are not substitutes for this residual check. Width termination occurs if `upper-lower <= fishing_tolerance*max(1,lower,upper)`, or if the midpoint rounds to an endpoint. It reports failure if the SPR residual has not met tolerance.

Every result contains:

- `fishing_level`, achieved `spr`, supplied `target`, and signed `residual = spr-target`;
- `iterations` (bisection evaluations) and `evaluations` (both endpoint evaluations plus bisection evaluations; excludes the unfished baseline);
- final `lower`, `upper`, `spr_lower` and `spr_upper`;
- `converged` and `status`.

Statuses are `converged`, `not_bracketed`, `max_iterations`, and `fishing_tolerance`. Endpoint convergence reports zero iterations. On failure, return the evaluated bracket endpoint with the smaller absolute residual, choosing the lower endpoint on a tie. On midpoint convergence, return that midpoint and the enclosing bracket. The caller must check `converged` before treating the fishing level as a solved target.

## Native representation and validation

Python returns dictionaries/lists, R named lists/vectors/matrices, Julia named tuples/vectors/matrices, and C++ vectors plus `PerRecruitResult`, `SprCurve`, and `SprTargetResult` in namespace `cstar::per_recruit`. Public names and argument order are consistent across languages. Code is native within each package and reuses that language's population numerical kernels; there is no cross-language compiled core. Inputs are not mutated.

Independent fixtures in `reference/generate_per_recruit_fixtures.py` use direct 750-digit Decimal equilibrium, catch and spawning equations, then export 35 significant digits and true double underflows as zero. Coverage includes 10 per-recruit models with 130 field comparisons, 12 equilibrium cases including rejection cases, three curves with 15 field comparisons, and 11 target cases. Target expectations use analytic one-class roots or deliberately constructed roots in an independently evaluated multi-age model. No production outputs generate expected results.

Native tests verify stationarity under the annual transition, unit-recruit death/outflow balance, multi-fleet reconciliation, monotonic SPR grids, weight scaling, positive female-fraction cancellation, solver failure statuses and diagnostics. Per-recruit results are also checked against a 300-year constant-recruitment projection. Expected field comparisons use `1e-323 + 1e-12*abs(expected)`. Solver roots are checked against analytic/constructed F within 2e-8 in addition to the actual residual criterion; expected SPR uses absolute 2e-10. These are numerical acceptance tolerances, not biological uncertainty estimates.

[NOAA technical guidance on reference points](https://spo.nmfs.noaa.gov/sites/default/files/NOAA-TM-NMFS-F-SPO-261.pdf) defines relative equilibrium spawning biomass per recruit and F-at-percent-SPR. [FAO's reference point discussion](https://www.fao.org/4/v8400e/V8400E02.HTM) distinguishes yield-per-recruit and reproductive-potential reference quantities. Terminal geometric accumulation and all implementation contracts are stated explicitly above and follow the existing annual model's assumptions. Independent scientific review remains pending.

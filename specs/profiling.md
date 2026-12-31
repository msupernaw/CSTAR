# Evaluated likelihood profiles and intervals

Scientific specification 0.15.0 adds two independent native routines per language with no new production dependencies. C++ uses `<cstar/profiling.hpp>` and namespace `cstar::profiling`; other packages export the same names directly. These routines validate **evaluated** profiles and extract grid-based crossings. They do not run an optimizer, choose a grid, refit nuisance parameters, schedule warm starts or catch backend exceptions.

## What is supplied

For a scalar parameter of interest x, a likelihood profile holds x fixed and minimizes the same NLL over all nuisance parameters. Holding nuisance parameters at their full-fit values instead produces a slice, which generally differs from a profile. The core cannot verify that supplied costs are nuisance minima or globally optimal; accepted flags are the caller's attestation under an appropriate fit-diagnostic contract.

The definition and likelihood-ratio construction are described in the [University of Minnesota likelihood notes](https://www.stat.umn.edu/geyer/3701/notes/models2.html). Under regular scalar-parameter asymptotics, 2*(profile_NLL-minimum_NLL) is compared with a chi-square cutoff on one degree of freedom. The default here is a **NLL increment** of 1.920729410347062, half the usual nominal 95% deviance cutoff. The distinction is illustrated in the [Duke profile-likelihood notes](https://www2.stat.duke.edu/courses/Fall03/sta216/lecture2.pdf).

Inputs must describe the same objective, data, weights and nuisance parameter space at all points. A full-fit reference should already have passed the user's fitting checks. Profile refits check gradients only for free nuisance coordinates: the gradient in the fixed parameter's direction generally is not zero. Boundary nuisance optima may require constrained/KKT checks beyond the conservative ordinary-gradient contract of `make_fit_result`.

## Validated profile table

`likelihood_profile(grid, nll, accepted, reference_parameter, reference_nll, nll_tolerance=1e-8)`

Grid is a nonempty, strictly increasing, finite signed vector, with no implicit sorting, duplicates or recycling. The finite reference parameter must occur **exactly** in the supplied grid. Include the actual fitted parameter value, rather than relying on a rounded grid point to coincide with it. Grid length cannot exceed 2147483647.

NLL is a matched numeric vector whose entries are finite signed values or +Inf. Negative density costs are valid. NaN and -Inf are errors even at rejected points. When a failed evaluation has no usable numeric cost, supply +Inf and a false acceptance flag; no artificial finite penalty is invented by the core. `accepted` is a matched native boolean vector, without integer/string coercion. Examples obtain it from a qualified nuisance fit's `converged` flag, preserving raw backend diagnostics separately.

A point is valid only when accepted is true **and** its NLL is finite. Every invalid point has stored `delta_nll=+Inf` as an explicit missing-cost sentinel, but its raw cost and acceptance flag remain available. The validity mask must always accompany this sentinel: it is a gap, not a valid point above the confidence threshold.

For valid points, delta=NLL-reference_NLL must be representable and finite. NLL tolerance is finite and nonnegative, in **absolute NLL units**, without multiplication by the objective's absolute magnitude. Small negative differences down to -tolerance are rounded to zero. Differences below -tolerance indicate a better accepted minimum and do not silently redefine the reference fit.

The anchor is valid only if it is accepted, finite and its cost agrees with reference_NLL within tolerance. An agreed anchor is pinned to delta zero. Its failed acceptance or cost disagreement takes priority over the better-minimum diagnosis.

The twelve result fields are:

| Field | Meaning |
|---|---|
| `grid`, `nll`, `accepted` | Fresh copies of the ordered supplied observations/flags |
| `valid` | Accepted and finite-cost mask |
| `delta_nll` | Nonnegative reference differences, or gap sentinel +Inf |
| `reference_parameter`, `reference_nll`, `nll_tolerance` | Explicit anchor and tolerance |
| `status` | `ok`, `invalid_anchor`, or `better_minimum` |
| `usable` | Status equals `ok` |
| `failed_points`, `accepted_points` | Counts of invalid and valid points respectively |

A table can remain usable with rejected points away from the anchor. `failed_points` counts all unusable points, including user-rejected or non-finite costs; it does not assert a particular backend failure cause. Invalid input types, dimensions, non-finite reference values or unrepresentable finite-cost differences raise native errors.

## Connected sampled interval

`profile_likelihood_interval(profile, cutoff=1.920729410347062)` revalidates the profile's raw grid, costs, flags and reference values. It does not trust cached validity masks, deltas, counts or status fields in a mutable input record. Cutoff is a finite, strictly positive NLL increment; no quantile package or confidence-level conversion is implicit.

Starting from the reference, each side scans adjacent points outward. Valid points with delta<=cutoff remain inside, including exact threshold plateaus and nonmonotone dips. The first strictly above-threshold valid point brackets the nearest component's crossing with its preceding inside point. A failed or non-finite refit encountered first blocks that side immediately: the routine never skips a gap or uses its +Inf sentinel as a high-cost bracket.

If the last inside point is exactly at cutoff, its coordinate is returned as a `grid_point` endpoint. Otherwise, the crossing is linearly interpolated between the two deltas in the **supplied grid coordinate**, with status `interpolated`. Interpolation is a grid approximation, not another nuisance optimization or exact root solve. A coarse grid, sharp bend or unseen interior excursion can affect the answer. Nonlinear transformations of a finite grid need not preserve this piecewise-linear approximation, even though an exact profile threshold is invariant under a one-to-one reparameterization.

Reaching a grid edge without a strictly outside bracket gives `grid_limit` and no endpoint, even if the last sampled value equals the threshold. That is insufficient sampled support for a bracketed endpoint; it is not evidence of a physically bounded or mathematically unbounded confidence interval. No extrapolation, parameter-support clipping or automatic grid expansion occurs.

The eleven result fields are:

| Field | Meaning |
|---|---|
| `profile` | Fresh canonical profile table |
| `cutoff` | Supplied NLL increment |
| `lower`, `upper` | Endpoint values, or unavailable |
| `lower_status`, `upper_status` | `grid_point`, `interpolated`, `failed_refit`, `grid_limit`, or `invalid_profile` |
| `lower_bracket`, `upper_bracket` | Sorted pair of supporting grid coordinates, or unavailable |
| `complete` | Both endpoints have supporting crossings |
| `status` | `complete`, `incomplete`, `invalid_anchor`, or `better_minimum` |
| `sampled_components` | Number of contiguous valid below-threshold runs in the whole sampled grid |

Unavailable endpoints/brackets use Python `None`, R `NULL`, Julia `nothing` or C++ `std::nullopt`. Unusable profile status prevents all interval reporting, with `invalid_profile` side statuses and zero sampled-component count.

**Complete refers only to the sampled component containing the reference.** It does not establish that the entire confidence set is connected, all nuisance optima were found, or no other accepted region exists outside the crossings. Rejected points or grid gaps beyond a crossing can hide additional regions. `sampled_components` counts observed runs; a failed point can separate runs without proving a true discontinuity. The routine does not merge separated modes into a misleading outer envelope or return the full union of confidence-set components. Inspect the full table and refine the grid as appropriate.

## Likelihood interpretation

The default increment is a nominal regular one-parameter likelihood-ratio threshold, not a universal calibration. Boundary estimates, weak identification, small samples, arbitrary weighted/penalized objectives and integrated random effects can require different reference distributions or calibration. A single grid-derived interval is not a posterior probability statement or a coverage study.

A constant objective offset cancels mathematically when used consistently for all costs and the reference. Very large offsets can still erase small differences in double precision; no tolerance can reconstruct information already lost during cost evaluation. An objective rescaling changes the NLL increment units and requires a correspondingly scaled cutoff. The core neither rescales likelihoods nor chooses a cutoff from Hessian/Wald errors.

## Verification

`reference/generate_profiling_fixtures.py` uses independent Decimal differences, declared threshold/plateau/gap cases and exact conditional-model calculations. It supplies 32 profile/domain cases with 240 profile fields and 200 interval fields. Cases include signed cost offsets, exact crossings, threshold plateaus, grid limits, failures before crossings, accepted infinite costs, disconnected sampled regions, nonmonotone curves, bad anchors, improved minima and malformed inputs.

Native tests additionally minimize a correlated quadratic analytically over its nuisance parameter, confirm the profile differs from a fixed-nuisance slice, verify threshold locations and moderate-offset invariance, reject invalid cutoff/flag types, and test fresh canonical results. Ordinary comparisons use absolute 1e-10 plus relative 1e-12.

## Optional nuisance-optimizer demonstrations

The four existing optional optimizer programs now profile the selectivity midpoint in the five-survey benchmark. At each physical midpoint grid value, they hold its transformed coordinate fixed and re-fit catchability and mortality using the external backend. Qualified nuisance reports contain only the two free coordinates, while all ten named likelihood contributions remain in the objective. The reference fit is inserted exactly into the grid and reused at that anchor.

The nominal grid spans 2.4 to 3.8 in steps of 0.02. Every accepted point is checked against an independent exact profile. At fixed midpoint m, the nuisance optimum is q=0.02/(s[1]+s[2]) and mortality=0.2, so the index contributions attain their common minimum. For observed first-bin probability p(m)=0.1+0.8*s[1]/(s[1]+s[2]), the remaining profile increment is:

    -300*log(p(m)/0.3) - 700*log((1-p(m))/0.7)

Decimal root finding gives endpoints about 2.66164865351 and 3.35926114129. The piecewise-linear grid interval is about **[2.66169475252, 3.35924437577]**, showing its finite-grid error separately from optimizer error. Examples require accepted-point increments and grid endpoints to agree within absolute 1e-5, and endpoints to be within 5e-4 of exact continuous roots.

Backend failures remain rejected even with a small gradient. Local R verification produced a line-search failure at midpoint 3.72, beyond the upper crossing; its status, message and cost remain visible and it is excluded from accepted-point reference comparisons. A complete local interval can still be bracketed before that gap, without asserting anything about unobserved regions beyond it. Each backend also deliberately limits a nuisance refit near 2.9, inside the component: the resulting lower side must be `failed_refit`, with no fabricated endpoint. These checks are in optional examples only, not the optimizer-free core runner.

Package version 0.15.0 exposes 96 routines per language without new production dependencies. Independent scientific review remains pending. Adaptive grids, optimizer scheduling, root-refitted endpoints, full confidence-set unions, constrained-boundary calibration and bootstrap coverage are later extensions.

## Adaptive refinement extension (0.17.0)

`refine_profile_interval` refines the existing crossing brackets through caller-supplied nuisance refits, with parameter-width tolerances and a shared callback budget. See [the adaptive specification](adaptive_profiling.md). It preserves the evaluated-profile and grid-interval routines' contracts.

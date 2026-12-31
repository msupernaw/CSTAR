# Adaptive refinement of evaluated profile crossings

Specification 0.17.0 adds one native routine per language:

    refine_profile_interval(profile, refit, cutoff=1.920729410347062,
                            parameter_tolerance=1e-6, max_evaluations=100)

C++ uses `<cstar/profiling.hpp>`, namespace `cstar::profiling`, and returns `RefinedProfileInterval`. Python, R and Julia export the same routine name. Each package now exposes 98 routines. No optimizer or other production dependency is added.

## Scope and initial data

The input profile follows [the evaluated-profile contract](profiling.md). Only its raw grid, costs, acceptance flags, reference parameter/NLL and NLL tolerance are trusted; cached deltas and status fields are rebuilt. The cutoff is a positive finite **NLL increment**, not a deviance. Its default is half the usual nominal 95% one-parameter chi-square cutoff; boundary, small-sample and weighted-objective calibration are not inferred.

The routine refines the initial crossing brackets found by `profile_likelihood_interval`. It never expands the supplied grid, explores other components, crosses a known failed point or extrapolates to an endpoint. A missing initial bracket retains `grid_limit`, `failed_refit` or `invalid_profile` on that side and uses no calls. A grid limit may coincide with a physical parameter bound; the routine has no bound metadata and does not label it an infinite interval or a calibrated boundary endpoint. Supply only feasible grid values and use a callback that respects nuisance bounds.

An unusable initial profile returns its canonical `invalid_anchor` or `better_minimum` status without invoking the callback. Invalid control arguments or a noncallable callback are still errors, even when no bracket can be refined.

## Callback contract

`refit(value)` receives one finite binary64 physical or optimizer coordinate matching the supplied grid. It must hold that parameter fixed, minimize the **same** objective over its nuisance parameters, and return:

| Language | Return |
| --- | --- |
| Python | dictionary with scalar `nll` and Boolean `accepted` |
| R | list with scalar numeric `nll` and logical `accepted` |
| Julia | record with properties `nll` and `accepted`, e.g. `(nll=cost, accepted=true)` |
| C++ | `ProfileRefit{nll, accepted}` |

Costs may be finite signed values or positive infinity. NaN and negative infinity are errors even when rejected. Dynamic languages reject Boolean costs, non-Boolean acceptance flags, missing values and nonscalar fields. Additional callback record fields are ignored; the caller should retain full fit reports and parameter values externally if needed. C++ types encode the scalar/Boolean contract.

The callback owns the optimizer, its tolerances, objective accounting, gradient checks, nuisance constraints, start strategy and convergence qualification. In particular, `accepted=true` is not inferred from a finite objective or backend success alone. The core never retries, changes a failed status or replaces a rejected fit with an analytic value. Exceptions and malformed callback results propagate as native errors; there is no partial return on an exception. The caller can retain its own callback trace.

A normal callback result is inserted into a fresh, sorted profile table, including rejected and infinite-cost results. Every callback point is new and strictly inside the current bracket; existing points and the reference are not re-evaluated. The original profile and caller-owned arrays are not modified. Core behavior is deterministic given the callback outputs; no random draws or parallel scheduling are implicit.

## Bisection and stopping rules

Each existing crossing bracket has an inside point (valid delta NLL <= cutoff) and an outside point (valid delta NLL > cutoff). The routine bisects it, retaining the inside/outside distinction after every accepted finite result. A midpoint equal to the cutoff is treated as **inside** and refinement continues toward the outside. Thus an exact sampled threshold does not cause an early stop on a threshold plateau.

Sides run lower first, then upper. `max_evaluations` is a **shared total callback budget**, including rejected results, with integer values from zero through `2147483647 - initial_grid_length`. The upper side may have no budget left after lower-side refinement. `parameter_tolerance` is finite and strictly positive in the supplied grid units; it is an absolute bracket-width tolerance. There is no relative tolerance, NLL-residual stop or implicit optimizer-accuracy assessment.

On each side, stopping precedence is:

1. If current bracket width <= parameter_tolerance, return its midpoint with side status `converged`, without another call.
2. If the shared callback budget is exhausted, return no endpoint and side status `evaluation_limit`.
3. If no floating-point midpoint lies strictly inside the bracket, return no endpoint and side status `precision_limit`.
4. Otherwise call the refit callback and update the profile/bracket, or stop on the cases below.

Midpoints avoid overflow when the difference of finite bracket endpoints is infinite. Width infinity cannot satisfy a finite tolerance. Adjacent representable points can still converge when their width meets the requested tolerance. A converged endpoint is the final bracket midpoint and **need not itself have been refitted**. Its supporting endpoints have qualified costs; the returned bracket is the accuracy diagnostic.

A rejected or positive-infinite new fit stops that side with `failed_refit` and no endpoint. Its last valid bracket is retained for diagnostics, but the failed interior point blocks using it as a successful crossing. The other side can continue with the remaining budget.

If a newly accepted finite cost beats the reference NLL by more than the profile's absolute `nll_tolerance`, the reference is invalidated: stop immediately, retain the augmented `better_minimum` profile, clear **both** endpoints (including an already refined lower endpoint), and set both side statuses and overall status to `better_minimum`. Small negative differences within that existing tolerance retain the profile's clamping convention.

## Result fields

The dictionary, list, named tuple or C++ struct has 16 fields:

| Field | Meaning |
| --- | --- |
| profile | Canonical augmented profile, including every normally returned callback sample |
| cutoff | NLL-increment threshold |
| parameter_tolerance | Requested absolute parameter bracket width |
| max_evaluations | Shared total callback limit |
| evaluations | Number of new callback evaluations |
| lower_evaluations, upper_evaluations | Per-side callback counts; their sum equals evaluations |
| lower, upper | Midpoint only for a converged side; otherwise unavailable |
| lower_status, upper_status | converged, evaluation_limit, precision_limit, failed_refit, grid_limit, invalid_profile or newly detected better_minimum |
| lower_bracket, upper_bracket | Latest sorted supporting pair, or unavailable if there was no initial bracket |
| complete | Both endpoints available |
| status | complete/incomplete, or unusable profile status |
| sampled_components | Below-cutoff valid sampled runs in the augmented profile; zero for unusable profiles |

Unavailable values use `None`, `NULL`, `nothing` and `std::nullopt` respectively. Failed sides do not return a stale interpolated endpoint. An initially invalid profile retains the original interval routine's `invalid_profile` side labels; a new better minimum explicitly invalidates both sides as described above.

## Accuracy and scientific limits

For a continuous true profile with accurately minimized nuisance fits, a retained inside/outside bracket contains a crossing. A midpoint from a width-tolerance stop is within half that width of some crossing in that bracket. This is **conditional numerical accuracy**, not a guarantee about nuisance optimization error, the nearest crossing, a global confidence set or statistical coverage. Inaccurate or discontinuous refits can create artificial sign changes. Hidden excursions or separate components between sampled points can be missed. No full confidence-set union is reconstructed, and a threshold plateau can have many roots; the sampled inside component is refined toward its outside edge.

The NLL baseline tolerance, parameter bracket tolerance and nuisance optimizer tolerances have different meanings. Tightening the bracket cannot repair incorrect acceptance flags, objective scaling, an inaccurate reference minimum or unstable nuisance fits. Parameter transformations change the interpretation of the width tolerance; any conversion of endpoints/brackets is the caller's responsibility.

## Checks and optimizer integration

`reference/generate_adaptive_profiling_fixtures.py` declares dyadic callback sequences and final brackets independently of the implementation, then uses 800-digit Decimal cost/difference calculations on exact binary64 inputs. Shared fixtures cover 33 cases (23 valid returns and ten control-domain errors) and 644 expected fields, including all profile fields, callback order, budgets, asymmetric failure, invalidation of a previously converged side, plateaus, disconnected samples and grid limits. Fixture comparisons use exact numeric equality.

Native properties also check the analytic quadratic roots +/-sqrt(0.5) to a 1e-9 bracket-width tolerance, copies/cached-field handling, malformed callbacks, propagated exceptions, adjacent-float precision limits and midpoint arithmetic across a span whose subtraction overflows.

The optional SciPy, R stats::optim, Optim.jl and NLopt examples retain full nuisance fit reports while refining the selectivity-midpoint crossings from their evaluated profiles. The existing independent binomial-profile roots are 2.661648653505167 and 3.3592611412903928. Each example checks final bracket widths <=1e-6 and endpoints within 1e-6 of these roots. The tested adapters require 30 additional nuisance refits. R's adaptive callback uses `pgtol=1e-6`, stricter than the common nuisance gradient qualification tolerance 1e-4, to avoid requesting unnecessary gradient precision from its line search; the original grid refits retain `pgtol=1e-8`, including their explicitly rejected point. No backend failure is overridden. Existing recovery, curvature, box-gradient and deliberately limited-refit checks remain active.

Independent scientific review, hosted CI and the full supported platform/version matrix remain pending.

## Finite-sample coverage validation

The [binomial coverage study](profile_coverage_study.md) checks adaptive endpoints and physical support boundaries against independent roots, then separates numerical accuracy, exact finite-sample coverage and Monte Carlo variation. It adds no production API and does not treat the nominal cutoff as an exact calibration.

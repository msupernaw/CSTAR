# Dependency-free fit diagnostics

Scientific specification 0.13.0 adds four native routines per language. C++ uses `<cstar/fit_diagnostics.hpp>` and namespace `cstar::fit_diagnostics`; other packages export the same names. The production libraries retain their existing standard-library-only runtime/build contract: no optimizer, numerical-array or automatic-differentiation package is added. Optional external optimizer examples are isolated under `examples/optimizers` and are excluded from the core regression runner.

## Finite-difference gradients

`finite_difference_gradient(objective, parameters, relative_step=1e-5)` evaluates a scalar callable in the supplied coordinate system. Parameters are a nonempty finite signed vector. Relative step s is finite with 0<s<=0.1. For coordinate x[i], requested h=s*max(1,abs(x[i])). The actual forward and backward distances are hf=(x[i]+h)-x[i] and hb=x[i]-(x[i]-h). Both displaced parameters must be finite and strictly on their requested sides; unrepresentable steps are errors.

A finite objective value is required at the center and every displaced point. The derivative uses unequal-spacing weights:

    g[i] = hb/(hf+hb) * (f(x+hf)-f(x))/hf
         + hf/(hf+hb) * (f(x)-f(x-hb))/hb

The actual distances account for floating-point asymmetry. Individual slopes and the resulting gradient must be finite; no one-sided fallback, clipping, adaptive step, bound projection or replacement of invalid objective values is implicit. Callback exceptions propagate. The objective should be deterministic and smooth on each stencil. Input vectors are copied for calls so callback mutation does not change caller-owned parameters; a callback must still evaluate the intended mathematical function.

The result contains `parameters`, center `objective`, `gradient`, `forward_steps`, `backward_steps`, `evaluations`, `relative_step`. Successful evaluation requires exactly 2*p+1 callback calls. The parameter count is limited so this counter fits a signed 32-bit integer. This is a numerical diagnostic, not automatic differentiation or an optimizer; step-size studies remain the caller's responsibility. Use optimizer coordinates when checking a gradient supplied to an optimizer. A transformed-coordinate gradient must include chain-rule derivatives, without adding a probability-density Jacobian to an ordinary MLE target.

## Comparing gradients

`check_gradient(analytic, numerical, absolute_tolerance=1e-5, relative_tolerance=1e-4)` accepts matched nonempty finite signed gradient vectors. Both must refer to the same ordered parameters, coordinate system, objective and evaluation point; this helper cannot infer or verify that provenance.

For each component, error=abs(analytic-numerical), tolerance=atol+rtol*max(abs(analytic),abs(numerical)). Atol is finite and nonnegative; 0<=rtol<1; at least one tolerance must be positive. Every component tolerance must be representable and finite. `passed` requires every error<=tolerance.

The eight fields are `analytic`, `numerical`, `absolute_errors`, `tolerances`, `scaled_errors`, `absolute_tolerance`, `relative_tolerance`, `passed`. Scaled error is error/tolerance, using stable difference/scale evaluation even if the raw absolute difference overflows. Zero error and zero tolerance give scaled error zero; a mismatch at zero rounded tolerance gives +Inf. Raw or scaled errors may be infinite; valid calculations do not intentionally produce NaN. Passing this comparison checks agreement, not correctness of two identically wrong implementations or smallness of the gradient.

## Bound proximity

`parameter_bound_diagnostics(parameters, lower, upper, tolerance=1e-6)` takes matched nonempty vectors. Parameters are finite. A lower bound can be finite or -Inf, and an upper bound finite or +Inf; parameters must satisfy lower<=value<=upper. Closed endpoints and fixed parameters (lower=upper=value) are accepted for reporting, independently of the earlier open-interval transform contract. Invalid directions of infinity, NaN and out-of-bounds parameters are errors. Tolerance t is finite with 0<=t<1.

Raw lower/upper distances are value-lower and upper-value. Distance can be +Inf for an unbounded side or an unrepresentable wide finite separation. A finite lower boundary is near when:

    value-lower <= t*max(1,abs(value),abs(lower))

The upper rule is analogous. Infinite sides are never near, including when t=0. A fixed parameter is near both finite boundaries. The unit floor of one makes this a parameter-scale heuristic, not a universal dimensionless measure; choose a tolerance consistent with parameter units. Use physical or optimizer-coordinate bounds explicitly, rather than mixing coordinates.

The ten fields are `parameters`, `lower`, `upper`, `lower_distances`, `upper_distances`, `near_lower`, `near_upper`, `fixed`, `tolerance`, `any_near_boundary`. Flags are native boolean vectors. Proximity is not itself a failure and does not establish a constrained optimum.

## Common fit report

`make_fit_result(parameter_names, parameters, optimizer_parameters, objective, reported_objective, gradient, optimizer, backend_status, message, iterations, evaluations, gradient_tolerance=1e-5, objective_tolerance=1e-8)` constructs a report; it does not run an optimizer or re-evaluate a model callback.

Parameter names are nonempty unique strings; physical parameters and optimizer coordinates are matched nonempty finite vectors of the same length. No transform is inferred. The objective is the native result of `assemble_objective`: its names, raw contributions and weights are revalidated and reassembled into fresh canonical accounting. Cached weighted values or totals in a mutable input object are not trusted. Reported objective is a separate scalar supplied from the backend and must be finite or +Inf. NaN and -Inf are errors. An unusable backend result with non-finite coordinates must be handled by its adapter rather than fabricated as a valid report.

Gradient is a matched finite vector in **optimizer coordinates**, or an explicit unavailable value: Python `None`, R `NULL`, Julia `nothing`, C++ `std::nullopt`. An empty numeric vector is invalid. Gradient infinity norm is max(abs(g)) when available and unavailable otherwise. Gradient tolerance is finite and nonnegative. Objective tolerance is finite with 0<=tolerance<1.

Backend name is a nonempty string, and message is a string (possibly empty). Backend status must already have been mapped by an adapter to exactly `converged`, `iteration_limit`, `evaluation_limit`, `failed` or `unknown`. The core does not interpret vendor codes or message text. Counts are integer-valued numbers between -1 and 2147483647, with -1 denoting unavailable. Backend count definitions differ, especially around numerical gradients; no cross-backend equality of counts is implied.

The nineteen fields are:

| Fields | Meaning |
|---|---|
| `parameter_names`, `parameters`, `optimizer_parameters` | Ordered parameter identity and both coordinate representations |
| `objective`, `reported_objective` | Canonical named breakdown and separate backend value |
| `gradient`, `gradient_inf_norm` | Supplied optimizer-coordinate gradient and infinity norm, or unavailable |
| `optimizer`, `backend_status`, `message` | Backend identity and explicit termination report |
| `iterations`, `evaluations` | Backend counts, or -1 |
| `gradient_tolerance`, `objective_tolerance` | Explicit diagnostic thresholds |
| `objective_consistent` | Both objective values finite and difference<=otol*max(1,abs(values)) |
| `gradient_available`, `gradient_small` | Availability and norm<=gradient_tolerance |
| `diagnostics_passed` | Objective consistency and small available gradient |
| `converged` | Backend status is `converged` **and** diagnostics pass |

Failed or limited runs remain reportable when their coordinates and other supplied fields meet this contract. A backend failure can have passing independent checks, or a backend success can have failing checks. Both facts remain visible. Infinite costs are valid report inputs but never satisfy objective consistency or qualified convergence, even when both costs are +Inf. Missing gradient never qualifies as converged. All result arrays and nested objective arrays are fresh.

These are deliberately conservative **first-order checks**, not a proof of a local minimum, global optimum, identifiability, Hessian definiteness or valid uncertainty estimates. At a constrained boundary the ordinary gradient need not vanish; the helper does not evaluate projected gradients, KKT conditions or fixed-parameter masks. Such a fit may be valid under a different constrained diagnostic contract while failing this one. The examples optimize smooth transformed coordinates and check proximity separately.

## Optional optimizer examples

The four standalone examples in `examples/optimizers` demonstrate SciPy L-BFGS-B, R `stats::optim` L-BFGS-B, Julia Optim.jl LBFGSB, and C++ NLopt LD_LBFGS. They fit a noiseless five-survey benchmark with three unknowns: catchability 0.02, selectivity midpoint 3 and mortality 0.2. Two true-age classes each start with 100 fish; survey fractions are 0,0.25,0.5,0.75,1. Logistic slope is log(3), and a symmetric 10% reading-error matrix gives observed probabilities (0.3,0.7) and counts (60,140) at each survey. Each index equals its theoretical value with fixed SD 0.1. This is a controlled recovery experiment, not a fitted real assessment or a stochastic uncertainty study.

All examples use the same shared observations and three starting points, preserve ten named full-likelihood contributions, compare independently coded analytic derivatives to the core numerical diagnostic, and check physical bound proximity. They use finite search guards in optimizer coordinates, with the known solution inside; the guards are not automatically selected by the library. No probability Jacobian is inserted in the MLE target.

Each adapter preserves native termination detail and makes a deliberately limited run that must not qualify as converged. In particular, NLopt's positive evaluation-limit code is mapped to `evaluation_limit`, not backend convergence. Backend result/status conventions are documented by [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html), [R](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/optim.html), [Optim.jl](https://julianlsolvers.github.io/Optim.jl/stable/user/minimization/), and [NLopt](https://nlopt.readthedocs.io/en/latest/NLopt_C-plus-plus_Reference/). Installation, supported example versions and run commands are isolated in [the example README](../examples/optimizers/README.md).

## Verification and dependency scope

`reference/generate_fit_diagnostics_fixtures.py` uses independent 800-digit Decimal arithmetic and polynomial derivative identities for 15 gradient-check cases, 17 bound cases, 12 finite-difference/domain cases and 19 fit-report/domain cases. Tests include absent gradients, false backend success, passing diagnostics with backend failure, objective mismatch, positive infinite costs, fixed/unbounded/wide bounds, callback counts/exceptions, output freshness and rejection domains.

Ordinary diagnostic comparisons use absolute 1e-10 plus relative 1e-12. Numerical derivative comparisons use absolute 1e-7 plus relative 1e-12; actual step distances use absolute 1e-15 plus relative 1e-12. Optional recovery checks use parameter tolerances (1e-6,1e-4,1e-4), objective agreement across starts within 1e-7 and gradient infinity norm <=1e-4. These are demonstration thresholds, not universal assessment criteria.

Package version 0.13.0 exposes 90 routines per language. The core projects do not find, install, import or link optional optimizer packages, and the default native test runner does not execute the external-optimizer examples. Independent scientific review remains pending. Hessian-based uncertainty, robust/projected convergence criteria, parameter schemas, likelihood profiling and automatic differentiation remain future work.

## Box-constrained extension (0.16.0)

A fifth routine, `box_gradient_diagnostics`, evaluates exact-active-bound first-order residuals for minimization. See [its specification](box_gradient.md). The four original routines and full-gradient fit-report semantics are retained.

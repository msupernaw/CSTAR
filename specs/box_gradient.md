# Box-constrained first-order diagnostics

Specification 0.16.0 adds `box_gradient_diagnostics(parameters, gradient, lower, upper, gradient_tolerance=1e-5)` to the fit-diagnostics module in all four native packages. C++ uses `<cstar/fit_diagnostics.hpp>` and namespace `cstar::fit_diagnostics`. This brings each package to 97 routines. There are no new production dependencies.

## Inputs and coordinates

The routine evaluates first-order conditions for **minimizing** a differentiable objective over a Cartesian box. All four vectors must be matched and nonempty. Parameters and gradient entries must be finite signed real values; Boolean values are rejected in dynamic languages. Bounds allow negative infinity only for lower endpoints and positive infinity only for upper endpoints. NaN, reversed bounds and parameters outside the closed box are errors. Finite equal bounds are allowed and designate a fixed coordinate. Gradient tolerance is a finite nonnegative scalar, with no upper limit.

Parameters, bounds and gradient must describe the same ordered coordinates and objective. For optimizer coordinates, supply the derivative with respect to those coordinates and their bounds. A physical-parameter gradient cannot be paired with transformed parameters. No coordinate conversion, gradient estimation, objective evaluation or optimization is performed.

Activity uses **exact equality after binary64 conversion**: `x[i] == lower[i]` or `x[i] == upper[i]`. A nearby interior point remains interior, however narrow the box. The proximity tolerance in `parameter_bound_diagnostics` is intentionally separate. The routine neither snaps parameters to bounds nor accepts infeasible points within a tolerance.

## Signed first-order residual

Let `g[i]` be the objective derivative. The returned `kkt_gradient[i]` is:

| Coordinate | Residual |
| --- | --- |
| Fixed (lower = upper = x) | 0 |
| At lower bound only | min(g, 0) |
| At upper bound only | max(g, 0) |
| Interior | g |

At a lower bound, positive derivatives point uphill along the only allowed positive direction, so they cause no violation. At an upper bound the opposite sign applies. A fixed coordinate has no feasible motion. Each nonzero residual retains the original derivative sign and identifies a feasible descent direction by its negative sign.

The residual infinity norm is the largest available decrease rate along feasible signed coordinate unit directions, or zero if none is available. This is a first-order box KKT residual; it is not the finite-step gradient mapping `x - clip(x-g, lower, upper)`. A gradient mapping would introduce a step scale and can cap the residual by a narrow box width. This routine uses no such step or subtraction, so extreme finite gradient magnitudes are preserved without overflow.

## Result

The result is a dictionary, R list, Julia named tuple or C++ `BoxGradientDiagnostics`, with these 12 fields:

| Field | Meaning |
| --- | --- |
| parameters, gradient, lower, upper | Independent copies of validated inputs |
| active_lower, active_upper | Exact-bound Boolean vectors; both true for fixed coordinates |
| fixed | Equal finite-bound Boolean vector |
| kkt_gradient | Signed residual vector defined above |
| gradient_inf_norm | Maximum absolute raw derivative, including fixed coordinates |
| kkt_inf_norm | Maximum absolute first-order residual |
| gradient_tolerance | Supplied absolute tolerance |
| stationary | Whether kkt_inf_norm <= gradient_tolerance |

Outputs do not alias caller-owned arrays. Every component satisfies `abs(kkt_gradient[i]) <= abs(gradient[i])`. With no active constraints, the residual equals the raw gradient. All fixed coordinates give a zero residual regardless of their raw derivatives.

`stationary` reports a necessary first-order condition within tolerance, not optimizer convergence, positive curvature, uniqueness, a local/global minimum or uncertainty validity. For example, the stationary maximum of `-x^2` at zero passes this first-order condition. The tolerance is objective- and coordinate-scale dependent; there is no automatic scaling.

## Fit reports and uncertainty

`make_fit_result` keeps its established full-gradient semantics. This new routine is a separate constrained diagnostic: do not overwrite its input gradient with the residual or relabel a failed backend run as converged. For a constrained acceptance decision, retain the backend status, objective-accounting checks, supplied coordinates and this separate report. A zero residual by itself does not override a failed optimizer or inconsistent objective.

An active inequality constraint does not automatically justify deleting its coordinate from a Hessian, projecting an inverse or using unconstrained Wald/LR calibration. Constrained covariance, second-order tests, equality/nonlinear constraints and calibrated boundary inference remain separate work.

## References, examples and checks

`reference/generate_box_gradient_fixtures.py` evaluates directional derivatives along permitted positive and negative unit directions using 800-digit Decimal arithmetic on exact binary64 input values. It generates 25 valid cases with 300 expected fields and 17 domain rejections. Cases include each bound/sign combination, fixed coordinates, unbounded sides, nearby interior points, narrow boxes, equality at the tolerance, signed zero and finite magnitudes from 1e-300 to 1e308. Native fixture comparisons use exact equality; no loose absolute tolerance masks tiny residuals.

Native property tests minimize `(x-target)^2` over `[0,1]`: only the clipped target passes with zero tolerance, and every nonstationary sampled point has a feasible decreasing displacement. They also check residual/raw norm ordering, output independence and type rejection. The new tests exposed and fixed Julia's bound Boolean validation before concatenation could promote a Boolean to an integer.

All four optional optimizer examples solve

    f(x,y,z) = (x+1)^2 + (y-3)^2 + (z-4)^2
    0 <= x <= 2, -2 <= y <= 1, z = 2.

Each optimizer fits the two free coordinates and the diagnostic includes the third fixed coordinate. At `(0,1,2)` the raw gradient is `(2,-4,-4)`, its infinity norm is 4 and the first-order residual is zero. Existing multi-start fisheries fitting, curvature and profile checks remain active. Optimizer packages remain isolated in the examples.

Independent scientific review and broad platform verification remain pending.

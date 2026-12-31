# Local curvature and uncertainty

Scientific specification 0.14.0 adds four independently implemented routines per language, without new production dependencies. C++ uses `<cstar/uncertainty.hpp>` and namespace `cstar::uncertainty`; R, Julia and Python export the same names directly. Matrices are finite numeric row arrays in C++/Python and actual matrices in R/Julia. Empty, ragged, non-finite or dimensionally invalid inputs are errors. Arrays are copied rather than mutated.

## Numerical Hessian from a gradient

`finite_difference_hessian(gradient, parameters, relative_step=1e-5, symmetry_tolerance=1e-6)` differentiates a **gradient callback**, not a scalar objective. The callback must return a finite vector matching the finite nonempty parameter vector, in the same ordered coordinate system. For optimizer-coordinate uncertainty, use the gradient of the full intended NLL in those coordinates. The helper does not infer transforms, negate a log likelihood, or insert a density Jacobian.

The stencil uses the actual forward/backward distances and unequal central weights already specified for `finite_difference_gradient`. Step s is finite with 0<s<=0.1 and requested h=s*max(1,abs(parameter)). Center and displaced gradients, individual slopes and final entries must be finite; representable steps on both sides are required. Callback exceptions propagate, and private copies protect caller-owned parameters. A successful result uses 2*p+1 **gradient calls**. If the supplied gradient itself computes objective finite differences, its internal objective calls are not counted here.

Rows of `raw_hessian` are gradient components; columns are perturbed coordinates. Relative asymmetry is max(abs(H[i,j]-H[j,i]))/max(abs(H)), evaluated using scaled operands to avoid overflow, with zero asymmetry for an all-zero matrix. `symmetry_passed` tests this against the supplied finite tolerance in [0,1). The reported `hessian` is the explicit average (H+H')/2, even if symmetry fails, so users can inspect it; failed raw symmetry is not silently repaired into usable uncertainty. Pass the raw matrix to the curvature check to retain its provenance.

The eleven fields are `parameters`, center `gradient`, `raw_hessian`, `hessian`, `forward_steps`, `backward_steps`, `evaluations`, `relative_step`, `symmetry_tolerance`, `relative_asymmetry`, `symmetry_passed`. The callback count must fit a signed 32-bit integer. Finite differences require step-size and smoothness judgment; symmetry alone does not establish a correct gradient or a minimum.

## Checked covariance from a Hessian

`covariance_from_hessian(hessian, symmetry_tolerance=1e-8, pivot_tolerance=1e-12, condition_limit=1e12, residual_tolerance=1e-8)` checks a finite, nonempty square matrix before interpreting its inverse as local covariance.

The routine first measures raw relative asymmetry using the rule above. If accepted, it averages corresponding entries. Every diagonal must then be positive. For D[i,i]=sqrt(H[i,i]), it forms the diagonal-scaled matrix A=D^-1*H*D^-1, using log scaling to avoid unrepresentable diagonal products. A has unit diagonal; scaling addresses parameter units without adding curvature or changing the target. Native Cholesky factorization of A requires positive pivots larger than `pivot_tolerance` (finite, in [0,1)). A negative pivot fails positive definiteness; a nonnegative pivot at/below threshold is treated as near singular.

Triangular solves compute A^-1. The scaled infinity-norm condition estimate is norm_inf(A)*norm_inf(A^-1), and must not exceed the finite `condition_limit` (at least one). This measures **diagonal-scaled** conditioning, not the unscaled Hessian condition number, and is not a general identifiability test. The factor pivots are order-dependent. The inverse check requires max(abs(A*A^-1-I))<=`residual_tolerance` (finite and nonnegative). Non-finite condition or residual calculations fail the corresponding check.

Only after these checks does the routine rescale C=D^-1*A^-1*D^-1. Covariance entries and strictly positive diagonal entries must be representable and finite. Underflow of off-diagonal entries to zero is allowed. Standard errors are sqrt(diag(C)); correlations are computed from A^-1 so they do not require products of extreme physical variances. Correlation rounding is bounded to [-1,1], with diagonal one.

The fifteen fields are:

| Field | Meaning |
|---|---|
| `hessian` | Explicit symmetric average of the validated input |
| `relative_asymmetry`, `symmetry_passed` | Raw symmetry diagnostic |
| `minimum_scaled_pivot` | Minimum Cholesky squared diagonal pivot reached, or unavailable |
| `scaled_condition` | Scaled infinity-norm condition estimate, or unavailable |
| `inverse_residual` | Scaled inverse residual, or unavailable |
| `covariance`, `standard_errors`, `correlation` | Results, available only on success |
| `status`, `success` | Explicit numerical outcome |
| `symmetry_tolerance`, `pivot_tolerance`, `condition_limit`, `residual_tolerance` | Thresholds used |

Unavailable fields use Python `None`, R `NULL`, Julia `nothing`, or C++ `std::nullopt`. Failure never returns partial covariance, SE or correlation arrays. Diagnostic condition/residual fields may be +Inf; intended valid results contain no NaN. Statuses are:

- `ok`: all checks passed and covariance is representable.
- `not_symmetric`: raw asymmetry exceeds tolerance.
- `not_positive_definite`: a nonpositive input diagonal, negative Cholesky pivot, incompatible scaled entries or unusable factor arithmetic.
- `near_singular`: a small nonnegative pivot, non-finite scaled inverse, or excessive/non-finite scaled condition estimate.
- `inaccurate_inverse`: the inverse residual fails its threshold.
- `unrepresentable_covariance`: rescaling cannot produce finite covariance with positive diagonals.

Invalid shapes, inputs or thresholds raise native errors, while numerically unusable curvature returns these statuses. No ridge, jitter, eigenvalue clipping, pseudoinverse, pivot reordering, fixed-parameter deletion or optimizer-specific approximate inverse is substituted. A positive-semidefinite or saddle-point Hessian is not accepted as ordinary free-parameter covariance.

## Delta-method propagation

`delta_method_covariance(covariance, jacobian, symmetry_tolerance=1e-8)` computes J*C*J' and standard errors for derived quantities. Input C must be numerically symmetric and strictly positive definite under the same diagonal-scaled factorization, with zero pivot threshold; invalid C raises an error. It does not invert C or impose the Hessian helper's inverse condition/residual filters. J is a finite, nonempty matrix with **derived-quantity rows and input-coordinate columns**, and its column count must match C.

The implementation forms a Gram matrix from J times a Cholesky factor of C to preserve the covariance interpretation without a new linear-algebra dependency. Intermediate products, sums and outputs must be finite; unsupported arithmetic overflow is an error rather than an arbitrary-precision fallback. Underflow may produce zeros. Output can be positive semidefinite: redundant or zero Jacobian rows are allowed and can have zero variance. Correlations are not returned because they are undefined for zero-variance outputs.

The result has `covariance`, `standard_errors`, `jacobian`. This is first-order propagation using an explicitly supplied Jacobian at the intended point, not a numerical Jacobian estimator or a second-order nonlinear correction. For exp/logistic parameter transforms, J contains forward derivatives, not the log density-Jacobian contribution to an objective.

## Explicit Wald intervals

`wald_intervals(estimates, standard_errors, critical_value=1.959963984540054)` returns estimate +/- critical_value*SE in the supplied coordinates. Estimates are finite signed values, SEs are matched finite nonnegative values, and the scalar critical value is finite and strictly positive. Result endpoints must be finite. Zero SE gives a point interval.

The five fields are `estimates`, `standard_errors`, `critical_value`, `lower`, `upper`. The default is the standard normal two-sided 95% critical value; no quantile library, degrees-of-freedom rule, Student-t adjustment, support clipping or simultaneous-coverage correction is implicit. To preserve support under an increasing transform, construct the working-coordinate interval and explicitly transform its endpoints. This generally differs from a symmetric physical-coordinate delta-method interval.

## Statistical interpretation

At a suitable interior MLE with a correctly specified, fully scaled NLL, inverse observed information is an asymptotic covariance approximation. The [large-sample MLE and delta-method notes](https://online.stat.psu.edu/stat415/Lesson08) describe the normal approximation and first-order transformation argument. These helpers implement local numerical quantities; they do not establish those statistical assumptions or verify the point is an optimum.

Check optimizer status, objective accounting, gradients, boundaries, and step-size stability separately. Inverting an arbitrary weighted score, penalized target, posterior curvature or a cost with a different overall scale does not automatically produce ordinary frequentist MLE uncertainty. Multiplying an objective by a rescales its inverse curvature by 1/a, without changing the point optimum. The examples retain the full intended likelihood scale and do not insert probability-Jacobian terms in an MLE objective.

Boundary estimates, weak identification, nonlinear transformations, small samples, missing nuisance parameters and integrated random effects can invalidate simple Wald coverage even with positive curvature. Fixed/constrained coordinates are not removed automatically. These are local approximations, not uncertainty calibration, likelihood profiles, bootstrap intervals or a proof of global convergence.

## Verification and examples

`reference/generate_uncertainty_fixtures.py` uses independent 800-digit Decimal arithmetic, Gauss-Jordan inverse references and polynomial derivative identities. Shared cases comprise 25 curvature/domain cases, 12 delta/domain cases, nine Wald/domain cases and nine numerical-Hessian/domain cases. Compact correctly rounded double tokens avoid long-decimal parsing differences at extreme scales. Coverage includes non-symmetry, singularity, indefinite matrices, extreme diagonal units, unrepresentable inverse scaling, rank-deficient derived quantities and zero SEs.

Native properties check H*C approximately equals I, reciprocal objective scaling, identity delta propagation, strict residual rejection, callback counts/mutation isolation and fresh arrays. R additionally compares an ordinary inverse to its standard solve routine. Matrix and interval references use absolute tolerance 1e-323 plus relative 1e-12; ordinary inverse identities use the existing diagnostic tolerance. Numerical Hessian comparisons use absolute 1e-7 plus relative 1e-12.

The four optional optimizer examples now compute a numerical Hessian of their independent analytic gradient after a qualified fit, require successful curvature checks, propagate covariance to physical parameters, and transform working-coordinate 95% interval endpoints. A separate exact observed-information calculation at the noiseless five-survey benchmark verifies the Hessian, working covariance and physical delta covariance. Example reference tolerances are absolute 1e-7 plus relative 1e-4 to accommodate finite differences and fitted-point differences. All three starts must continue to pass recovery checks; limited runs are not assigned accepted uncertainty.

For this benchmark, physical standard errors are approximately (0.00165504,0.17587493,0.07000127) for catchability, midpoint and mortality. Transformed working-coordinate intervals are approximately (0.0170056,0.0235217), (2.65746,3.34254), and (0.100717,0.397151). These are controlled numerical reference results, not empirical coverage claims.

Package version 0.14.0 exposes 94 routines per language with no new production dependency. Independent scientific review remains pending. Likelihood profiling, bootstrap coverage, robust sandwich covariance, constrained information, second-order delta corrections and uncertainty for integrated recruitment effects remain later work.

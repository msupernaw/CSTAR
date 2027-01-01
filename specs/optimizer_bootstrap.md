# Parametric bootstrap with numerical fisheries-model refits

The four optional optimizer examples now perform parametric bootstrap refitting of their fitted survey-index and age-composition model. They use SciPy L-BFGS-B, R stats::optim L-BFGS-B, Optim.jl LBFGSB and NLopt LD_LBFGS respectively. This is an example/validation extension: production sources, package version 0.18.0, the 99-routine registry and runtime dependencies are unchanged.

## Fitted model and sampling design

The original benchmark has two true age classes (ages 2 and 4), each starting with 100 fish, and surveys at times 0, 0.25, 0.5, 0.75 and 1. All fish have the same mortality M. Define

    s_a(m) = logistic(log(3)*(a-m))
    expected_index(t) = 100*q*(s_2+s_4)*exp(-M*t)
    p(m) = 0.1 + 0.8*s_2/(s_2+s_4).

Here q is catchability, m is the selectivity midpoint and p is the first observed age-bin probability after the fixed ageing-error matrix [[0.9,0.1],[0.1,0.9]]. The full objective is the sum of five independent normal index NLLs and five independent two-bin multinomial NLLs, retaining all density/probability constants and named contributions. MLE coordinate transformations add no density Jacobian.

The original data are the existing noiseless recovery benchmark. Each adapter first fits them from three starts and selects its qualified lowest-NLL result. The fitted anchor agrees closely with (q,m,M)=(0.02,3,0.2); actual native fitted values are used for simulation and are saved in the output reports.

For each of 199 bootstrap datasets and each survey:

    index_star = expected_index(t; fitted_parameters) + 0.1*z
    count_1_star = inverse_Binomial_CDF(200, p(fitted_midpoint), u)
    count_2_star = 200-count_1_star.

Survey times, index SD=0.1, sample sizes, ageing error, abundance and all other design quantities are held fixed. Normal errors and composition draws are independent across surveys and replicates. Normal observations are not truncated or resampled if negative. Compositions are generated directly on the observed-bin scale, which is the binomial marginal implied by this fixed independent reading-error model.

The supplied z and u values come from standard-library `random.Random(20270102)` in the reference generator. It draws one standard normal and one uniform per survey, giving 995 survey records. They are stored with independently calculated data values in `optimizer_bootstrap_data.csv`. Native programs reconstruct their data from their fitted anchor and the supplied random variates; expected observations are checked, never substituted into the fitting path. Index agreement is checked within 1e-6 and counts agree exactly. Small fitted-anchor rounding differences between solvers are therefore explicit and bounded.

The experiment is conditional on one fitted original dataset. It is not an outer repeated-sampling coverage study. Running the same 199 datasets through four optimizers does not create 796 independent bootstrap samples.

## Refits and acceptance

All three parameters are numerically refitted for each generated dataset, starting from the original fitted optimizer coordinates. The coordinate box is

    (log(q), log((m-0.5)/(5.5-m)), log(M))
    lower = (-7,-3,-4), upper = (-1,3,0).

The encoded midpoint box is narrower than the open physical transform interval (0.5,5.5). Mortality has lower bound exp(-4) and upper bound 1. The adapters use a maximum of 500 iterations/evaluations according to their native API. SciPy, R and Julia request gradient tolerances 1e-6; NLopt uses its existing objective/step stopping settings. Their native counters are not interchangeable performance measurements.

A bootstrap fit is accepted only when:

1. Its mapped backend status is `converged` (positive limit codes are not convergence).
2. `make_fit_result` confirms consistent recomputed/reported objective accounting.
3. `box_gradient_diagnostics` reports a residual infinity norm <=1e-4 in the same optimizer coordinates and box.

The original full-gradient fit report is preserved. Its `converged` flag is not overwritten when a boundary-aware report is appropriate. A nonzero raw gradient at an exact active bound can coexist with a small constrained residual. No proximity snapping, failure relabeling, oracle replacement or retry policy is used. The original recovery, gradient, curvature and profile checks still run.

Native failure statuses retain their messages and current parameter/gradient information. The NLopt bootstrap adapter also records runtime failures from its optimization call; an unavailable backend objective is represented by positive infinity, leaving objective consistency false, while the recomputed objective remains available. Unexpected domain/programming errors are not replaced by fabricated estimates.

## Independent reduced-model references

`reference/generate_optimizer_bootstrap_fixtures.py` imports no CSTAR package or numerical optimizer. It calculates data, fit references and full-ensemble bootstrap summaries using 80-digit Decimal arithmetic, with a Machin-series pi calculation for normal density constants.

This particular benchmark separates conveniently. Let the pooled observed first-bin fraction be p_hat, and r=(p_hat-0.1)/0.8. With x=exp(log(3)*(m-2)),

    x = (9-18*r)/(10*r-1)
    m = 2 + log(x)/log(3).

The index model is A*exp(-M*t), where A=100*q*(s_2+s_4). For each fixed M the normal least-squares amplitude is

    A(M) = sum(y_j*exp(-M*t_j)) / sum(exp(-2*M*t_j)).

The generator minimizes the resulting one-dimensional bounded normal objective by 190 golden-section steps, compares both mortality bounds and checks an additional 33-point grid. It then recovers q from A and evaluates the full normal/multinomial NLL independently. It explicitly verifies that the q and m bounds are inactive for these reference datasets. This is a benchmark-specific high-precision reference, not a proof of global minimization for arbitrary assessments.

Fixtures contain 199 three-parameter fit/objective references and six full-ensemble summary rows (three parameters by two interval methods). Accepted numerical fits must agree with the reference parameters within (2e-7,2e-5,2e-5), and with the independent optimum's NLL evaluated on the reconstructed native data within 1e-6. Reference costs also agree across the tiny anchor differences. Selected noisy-dataset analytic gradients are compared with central finite differences.

The network-free native Python suite verifies all supplied datasets and all reduced reference likelihoods/first-order conditions without SciPy. Importing the optional Python model does not import SciPy or NumPy; numerical optimizer loading is deferred until a fitting call.

## Bootstrap summaries and failure accounting

For each physical parameter, both percentile and basic intervals use `bootstrap_interval` with confidence 0.95. Each report contains attempted/successful/failed counts, estimated bootstrap bias, sample SD and Monte Carlo SE of the bootstrap mean/bias. The same whole-fit acceptance flag applies to all three parameters. Basic intervals are not clipped or transformed implicitly.

If any native fit is rejected, its raw parameters and diagnostics remain recorded; it is not filled from the independent oracle. Summary validation conditions the independent reference fits on the **same native acceptance mask**. This checks numerical propagation while making selection explicit; it does not justify interpreting a failure-conditioned interval as nominally calibrated. Full-ensemble reference summaries are checked only when all 199 fits are accepted.

The verified runs accepted all 199 bootstrap fits on each backend. Approximate physical summaries are:

| Parameter | Percentile interval | Basic interval | Bootstrap SE | Estimated bias | Bias MC SE |
| --- | --- | --- | ---: | ---: | ---: |
| Catchability | [0.0174860, 0.0241787] | [0.0158213, 0.0225140] | 0.00172862 | 0.000213142 | 0.000122538 |
| Midpoint | [2.69415, 3.36252] | [2.63748, 3.30585] | 0.173294 | 0.00747292 | 0.0122845 |
| Mortality | [0.0778284, 0.333020] | [0.0669796, 0.322172] | 0.0666879 | 0.00643787 | 0.00472738 |

These are Monte Carlo summaries from a modest B=199 experiment. The bias MC SE does not estimate endpoint Monte Carlo error, and no coverage claim follows from these intervals or cross-optimizer agreement. The earlier [binomial coverage comparison](bootstrap_coverage_study.md) demonstrates why boundary and sparse-data calibration need separate study.

## Genuine limited replay and boundary stress checks

Two extra fits are explicitly excluded from the 199-member bootstrap ensemble:

- A replay of the first noisy dataset uses a deliberately tiny native iteration/evaluation limit. Its backend status must remain non-converged. Adding this rejected replay only to a separate accounting check increases the failure count by one and leaves accepted-only summary endpoints unchanged. This uses a real limited optimizer call, not an injected missing estimate or a fabricated failure flag.
- A constant-index stress dataset (all five indices equal 2, original age counts unchanged) has an independently calculated optimum at M=exp(-4). The adapters must recover it, accept its small box residual and retain its nonzero raw gradient (about 0.0838568 in optimizer infinity norm). The raw full-gradient convergence flag remains false. This proves the constrained policy is distinct from silently zeroing a gradient or overriding the backend. None of the 199 simulated reference optima happens to hit this bound, so the stress fit is identified separately rather than presented as a simulated outcome.

## Inspectable reports and cross-backend checking

Each adapter writes an ignored CSV under `build/examples`:

    bootstrap-python.csv
    bootstrap-r.csv
    bootstrap-julia.csv
    bootstrap-cpp.csv

Each has 202 records: one original reference fit, 199 bootstrap fits, one limited replay and one boundary stress fit. The `kind` column separates them. Records retain physical/optimizer coordinates, raw gradients and norms, constrained residuals, bound activity, objective accounting and all ten named components, raw convergence, mapped backend status, complete native messages and native counters. Numeric values use round-trip precision, including explicitly formatted R CSV numbers. Messages are CSV-quoted even when they contain newlines.

After running the optional examples with their existing isolated environments, run:

```sh
python3 -S tests/parity/check_optimizer_bootstrap.py
```

The checker uses only the Python standard library. It reconstructs simulated data from each recorded anchor, recomputes full likelihoods independently, checks report/gradient/constraint consistency, verifies accepted fits and conditional summaries against the reduced references, checks both diagnostic controls, and compares common accepted fits across providers. It writes `build/examples/bootstrap-comparison.csv` with all parameter/method summaries. To check one available backend, pass e.g. `--providers python`.

The production dependency boundary remains unchanged. These examples do not implement feedback dynamics, uncertainty in the fixed design/ageing matrix, an outer assessment coverage experiment, calibrated bootstrap methods or automatic numerical-optimizer recovery. Independent scientific review and broader platform verification remain pending.

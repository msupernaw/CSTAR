# Optional optimizer examples

These examples are separate from the CSTAR libraries and core tests. They demonstrate a common fit report using established optimizers, with no new production dependencies. Run from the repository root. Each fits the same three-parameter, five-survey noiseless benchmark from three starts, checks gradients and recovery, and verifies that a deliberately limited run is not reported as converged. Each now also simulates and numerically refits 199 shared bootstrap datasets, summarizes all three parameters and exports complete fit diagnostics.

See [the fit diagnostic specification](../../specs/fit_diagnostics.md) for coordinate, gradient and status conventions. The examples now compute checked local Hessian/delta-method uncertainty and transformed working-coordinate Wald intervals. They do not establish coverage or global convergence. Their analytic gradients are specific to this benchmark.

## Python / SciPy

Use a separate environment (Python 3.10+ for these example requirements):

```sh
python3 -m venv build/optimizer-venv
build/optimizer-venv/bin/python -m pip install -r examples/optimizers/requirements.txt
PYTHONPATH=packages/python build/optimizer-venv/bin/python examples/optimizers/python_fit.py
```

SciPy and its NumPy dependency are example-only. Local verification used SciPy 1.18.1 and NumPy 2.6.0 with Python 3.14. The adapter maps `success` to backend convergence. For status 1 it recognizes native iteration/evaluation wording and otherwise reports `unknown`; other failures map to `failed`. The full native message is preserved.

## R / stats::optim

```sh
Rscript examples/optimizers/r_fit.R
```

Only the R-distributed stats package is used, and only in the example. Convergence codes 0 and 1 map to `converged` and `iteration_limit`; other codes map to `failed`. The native code/message is retained. `optim` does not expose an iteration count here, so the common report uses -1. Function counts use the backend's definition and exclude some gradient-related work.

## Julia / Optim.jl

Use an ignored project/depot, leaving `packages/julia/Project.toml` unchanged:

```sh
mkdir -p build/examples/julia-project
cp examples/optimizers/Project.toml build/examples/julia-project/Project.toml
JULIA_DEPOT_PATH="$PWD/build/julia-depot" julia --project=build/examples/julia-project -e 'using Pkg; Pkg.develop(path="packages/julia"); Pkg.instantiate()'
JULIA_DEPOT_PATH="$PWD/build/julia-depot" julia --startup-file=no --project=build/examples/julia-project examples/optimizers/julia_fit.jl
```

The adapter uses Optim 2.3+ LBFGSB with an explicit analytic gradient; local verification used Optim 2.3.2 on Julia 1.13. Core CSTAR retains its own older Julia compatibility contract; this optional example requires a Julia version compatible with Optim 2.3. The report retains the native textual result and maps `converged`/iteration-limit flags explicitly.

## C++ / NLopt

Install or build NLopt separately, then configure this standalone example project:

```sh
cmake -S examples/optimizers -B build/optimizer-cpp -DCMAKE_PREFIX_PATH=/path/to/nlopt/prefix
cmake --build build/optimizer-cpp
ctest --test-dir build/optimizer-cpp --output-on-failure
build/optimizer-cpp/cpp_fit tests/fixtures
```

The optional project links `NLopt::nlopt`. The production CMake project never searches for NLopt. Local verification used NLopt 2.11.0 built under `build/examples`, and compiled the adapter with `-Wall -Wextra -Werror -pedantic`. Positive evaluation/time limits are not treated as successful convergence: evaluation limit maps to `evaluation_limit`, time limit to `failed`, and native result codes are retained. Iterations are unavailable (-1); evaluations come from NLopt.

## Results and dependency boundaries

All four backends recover approximately (catchability, midpoint, mortality)=(0.02,3,0.2), with total NLL about 7.02847114675. Small differences in gradients, parameter digits and evaluation counts are expected. Each report separates the backend status from the independent objective/gradient checks and exposes the full named objective breakdown. Physical bound proximity is checked separately.

The default `python3 tests/parity/run.py` remains network-free and optimizer-free. Optional packages are not imported by the core Python module, added to the R DESCRIPTION or Julia library project, linked by the production CMake target, or declared as Python runtime requirements. Installed optional environments, backend source and binaries belong under ignored `build/` directories; they are not vendored or published with the library.

## Local uncertainty checks

After each qualified original-data recovery fit, all four examples differentiate their analytic gradient, check raw Hessian symmetry and positive curvature, invert only accepted curvature, and propagate covariance with an explicit physical-parameter Jacobian. They compare the numerical Hessian/covariances to an independent exact observed-information reference at the noiseless optimum. Printed physical standard errors are about (0.00165504,0.17587493,0.07000127). Intervals are constructed in optimizer coordinates and transformed back; this preserves the positive/bounded supports and differs from a symmetric physical-coordinate Wald interval. See [the uncertainty specification](../../specs/uncertainty.md). These local approximations do not demonstrate sampling coverage, and limited/failed fits are not assigned accepted uncertainty.

## Likelihood profiling

The examples also profile the physical selectivity midpoint, fixing it at each supplied grid point and re-fitting catchability and mortality. Only nuisance-coordinate gradients enter those fit reports. A reference anchor is inserted exactly; accepted-point increments are checked against the benchmark's exact binomial profile. The connected grid interval is about [2.661695,3.359244], compared with exact continuous roots [2.661649,3.359261]. This is a piecewise-linear grid approximation at a nominal regular one-parameter likelihood-ratio cutoff, not a coverage study or an exact root-refitted interval.

Rejected backend results remain gaps, even if their gradients are small. On the verified R run a line-search failure at 3.72 remains explicitly rejected outside the bracketed component; the interval is obtained entirely before that gap. Each example also deliberately limits a nuisance refit near 2.9 and verifies that the lower endpoint becomes unavailable with status failed_refit. Only accepted points are compared to exact profile costs; no reference value is used to fill a failed fit. See [the profiling specification](../../specs/profiling.md) for disconnected regions, grid limits and calibration limitations. The original full-fit multi-start, first-order and curvature checks remain active.

## Boundary-optimum diagnostic

Each adapter also optimizes `(x+1)^2 + (y-3)^2 + 4` over `x in [0,2]`, `y in [-2,1]`, then includes the fixed coordinate `z=2` from the full quadratic `(x+1)^2+(y-3)^2+(z-4)^2`. The known optimum `(0,1,2)` has raw gradient `(2,-4,-4)` and zero box KKT residual. `box_gradient_diagnostics` checks exact active bounds and fixed coordinates without changing `make_fit_result`'s full-gradient acceptance rule. This condition alone does not certify a minimum or override backend failures. See [the contract](../../specs/box_gradient.md).

## Adaptive profile crossings

The adapters retain every new nuisance report and pass its canonical NLL plus qualified convergence flag to `refine_profile_interval`. After the evaluated grid, they refine both crossing brackets to width <=1e-6 with a shared budget of 100 calls, checking endpoints against independent binomial-profile roots rather than the earlier grid interpolation. Tested runs use 30 new nuisance refits and return approximately [2.661648865, 3.359261169].

R uses `pgtol=1e-6` for these adaptive refits, stricter than the shared nuisance gradient qualification threshold 1e-4. Original grid calls retain `pgtol=1e-8`; their naturally failed refit remains rejected. No backend failure is overridden. The core does not retry or schedule optimizers. Failed callbacks block endpoints, and better minima invalidate both; independent native tests exercise these conditions and shared-budget exhaustion. The width tolerance does not measure optimizer error or confidence coverage. See [the contract](../../specs/adaptive_profiling.md).

## Parametric bootstrap with numerical refits

Each adapter simulates independent normal survey indices and observed two-bin compositions from its qualified original fit, using supplied random variates. It numerically refits all three parameters for 199 datasets, retains native failures, and reports physical percentile/basic intervals, bias, bootstrap SE and bias Monte Carlo SE. Constrained acceptance combines backend convergence, objective consistency and an exact-bound KKT check while retaining the original raw-gradient report. A real budget-limited replay and an independently referenced mortality-bound stress fit stay outside the bootstrap ensemble.

Reports are saved to ignored `build/examples/bootstrap-{python,r,julia,cpp}.csv`. Run `python3 -S tests/parity/check_optimizer_bootstrap.py` after all four examples to reconstruct likelihoods and compare accepted fits and summaries without importing an optimizer. Use `--providers python` (or another subset) when checking fewer backends. The checker writes `build/examples/bootstrap-comparison.csv`.

See [the experiment specification](../../specs/optimizer_bootstrap.md) for the sampling model, independent reduced references, acceptance masks, report schema and limitations. This is one fitted-data bootstrap example, not a coverage or global-convergence demonstration. No production dependency or routine is added.

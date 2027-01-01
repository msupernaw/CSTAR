# CSTAR

Native fisheries stock assessment routines in C++, R, Julia, and Python. Each language implements the mathematics independently; specifications and numerical fixtures are shared.

The life-history module now contains 22 routines across all four languages: growth and inverse growth, length–weight conversion, fecundity, maturity, natural mortality estimates, survival, and normal/lognormal age–length keys. This is an early development package; scientific review, release licensing, package metadata and distribution preparation remain pending. Legacy C++ entry points remain available; recruitment and selectivity headers have include and documentation fixes.

The recruitment module adds nine deterministic routines: constant recruitment, Beverton–Holt, Ricker, their equilibrium/steepness forms, powered depensatory Beverton–Holt, Shepherd, and Deriso–Schnute. See the [equation reference and legacy audit](specs/recruitment.md).

The selectivity module adds eight routines for logistic and Gaussian shapes, tabulated curves, grid evaluation and explicit sampled-maximum normalization. See the [selectivity reference](specs/selectivity.md).

The population module adds eleven routines for competing mortality, Baranov catches, annual age transitions, biomass and deterministic projections. See the [timing and equation reference](specs/population.md).

The per-recruit module adds five routines for equilibrium survivorship, fleet-specific yields, fractional SPR curves and bounded SPR target solving with explicit failure diagnostics. See the [per-recruit reference](specs/per_recruit.md).

The catch-inversion module adds three routines for fixed-abundance forward catch summaries, catch curves, and bounded target inversion in numbers or biomass. It reports bracket failures, impossible targets and non-identifiable cases separately. See the [catch-inversion reference](specs/catch_inversion.md).

The observation module adds eight routines for instantaneous survey indices, age compositions, full normal/lognormal/multinomial likelihoods and residual diagnostics. See the [observation reference](specs/observations.md) and matching [Python](examples/observations.py), [R](examples/observations.R), [Julia](examples/observations.jl) and [C++](examples/observations.cpp) simulations.

The overdispersion module adds three Dirichlet–multinomial routines: full likelihood, variance-matched effective sample size and marginal residual diagnostics. See the [parameterization and numerical contract](specs/overdispersion.md), including the initial one-million-count likelihood cap, and Polya urn examples in [Python](examples/overdispersion.py), [R](examples/overdispersion.R), [Julia](examples/overdispersion.jl) and [C++](examples/overdispersion.cpp).

The ageing-error module adds five routines for validating conditional matrices, normal reading errors with absorbed tails, mapping expected amounts and compositions, and composing classification steps. Matrices use true-age rows and observed-bin columns. See the [ageing-error reference](specs/ageing_error.md) and integrated [Python](examples/ageing_error.py), [R](examples/ageing_error.R), [Julia](examples/ageing_error.jl) and [C++](examples/ageing_error.cpp) examples.

The estimation module adds seven routines for positive/bounded parameter transforms, their inverses, explicit log Jacobians and named objective accounting. See the [estimation reference](specs/estimation.md) and known-parameter recovery examples in [Python](examples/estimation.py), [R](examples/estimation.R), [Julia](examples/estimation.jl) and [C++](examples/estimation.cpp).

The stochastic-recruitment module adds five routines for independent/AR(1) log deviations from supplied innovations, full Gaussian deviation densities and explicit mean/median scaling. See the [process and bias-correction reference](specs/stochastic_recruitment.md) and integrated projection examples in [Python](examples/stochastic_recruitment.py), [R](examples/stochastic_recruitment.R), [Julia](examples/stochastic_recruitment.jl) and [C++](examples/stochastic_recruitment.cpp).

The fit-diagnostics module provides five dependency-free routines for finite-difference gradients, gradient comparisons, bound proximity and common fit reports. See the [diagnostic contract](specs/fit_diagnostics.md) and isolated [optional optimizer examples](examples/optimizers/README.md) using SciPy, R stats, Optim.jl and NLopt. No optimizer dependency is added to the libraries.

The uncertainty module adds four dependency-free routines for numerical Hessians from gradients, checked inverse curvature, delta-method covariance and explicit Wald intervals. See the [local uncertainty contract](specs/uncertainty.md); the [optional optimizer examples](examples/optimizers/README.md) also validate standard errors and transformed intervals against independent references.

The profiling module adds two dependency-free routines for evaluated likelihood profiles and grid-based connected intervals. See the [profile contract](specs/profiling.md); the [optional optimizer examples](examples/optimizers/README.md) now fix a parameter and re-fit its nuisance parameters, preserve failed points as gaps, and compare endpoints to an exact reference.

See [the development plan](DEVELOPMENT_PLAN.md), [scientific conventions](specs/conventions.md), [growth specification](specs/von_bertalanffy.md), and [coverage matrix](specs/coverage.csv).

From the repository root, run all native suites against the shared fixtures:

```sh
python3 tests/parity/run.py
```

This requires CMake, a C++17 compiler, Python 3.9+, R, and Julia 1.6+. Each package can also run separately:

```sh
cmake -S packages/cpp -B build/cpp
cmake --build build/cpp
ctest --test-dir build/cpp --output-on-failure
PYTHONPATH=packages/python python3 -m unittest discover -s packages/python/tests
Rscript packages/R/tests/test_growth.R
julia --startup-file=no --project=packages/julia packages/julia/test/runtests.jl
```

Example calls use `(linf, k, t0, age)` consistently:

```cpp
#include <cstar/growth.hpp>
double length = cstar::growth::von_bertalanffy(100, 0.2, 0, 5);
```

```r
source("packages/R/R/growth.R")
von_bertalanffy(100, 0.2, 0, 5)
```

```julia
using CSTAR  # Start Julia with --project=packages/julia
von_bertalanffy(100, 0.2, 0, 5)
```

```python
from cstar import von_bertalanffy  # Add packages/python to PYTHONPATH
von_bertalanffy(100, 0.2, 0, 5)
```

See the [life-history equation and API reference](specs/life_history.md) and the runnable [Python](examples/life_history.py), [R](examples/life_history.R), [Julia](examples/life_history.jl), and [C++](examples/life_history.cpp) examples. Scalar calls remain explicit; age–length keys accept vectors. Legacy root headers retain their original meanings.

Recruitment examples are available in [Python](examples/recruitment.py), [R](examples/recruitment.R), [Julia](examples/recruitment.jl), and [C++](examples/recruitment.cpp).

Selectivity examples are available in [Python](examples/selectivity.py), [R](examples/selectivity.R), [Julia](examples/selectivity.jl), and [C++](examples/selectivity.cpp). Raw values are preserved by default; normalization is explicitly requested over a supplied grid.

Integrated five-year population examples are available in [Python](examples/population.py), [R](examples/population.R), [Julia](examples/population.jl), and [C++](examples/population.cpp). They connect growth-based weights, maturity, two-fleet selectivity, supplied recruitment and annual accounting.

Per-recruit and target-solving examples are available in [Python](examples/per_recruit.py), [R](examples/per_recruit.R), [Julia](examples/per_recruit.jl), and [C++](examples/per_recruit.cpp). Check the solver’s `converged` field before using its fishing level.

Known-rate catch inversion and annual-step integration examples are available in [Python](examples/catch_inversion.py), [R](examples/catch_inversion.R), [Julia](examples/catch_inversion.jl), and [C++](examples/catch_inversion.cpp). Catch targets use fixed starting abundance and fixed fleet mortality proportions.

The box-constrained gradient diagnostic checks minimization first-order conditions at exact active and fixed bounds. See the [bound-aware gradient contract](specs/box_gradient.md). The optional optimizer examples verify a boundary optimum whose raw gradient is nonzero and whose constrained residual is zero.

Adaptive profile refinement adds callback-based bisection of evaluated crossing brackets, explicit parameter accuracy and evaluation limits, and preserved failed refits. See the [adaptive profiling contract](specs/adaptive_profiling.md); all four optional optimizer examples compare refined endpoints to independent exact roots.

A reproducible [profile-interval coverage study](specs/profile_coverage_study.md) compares 10,000 supplied simulations per scenario with exact binomial coverage in all four languages. It checks all possible counts, physical boundary handling and high-precision endpoints. Exact coverage differs from the nominal 95% target in sparse/discrete cases; no production dependencies or routines are added.

The bootstrap module adds supplied-fit percentile/basic intervals, bias, sample standard errors, bias Monte Carlo errors and explicit failure accounting. Each package now exposes 99 routines. See the [summary contract](specs/bootstrap.md) and [four-language parametric bootstrap coverage study](specs/bootstrap_coverage_study.md), which compares finite and limiting bootstrap coverage with LR intervals and retains boundary degeneracy.

The [numerical fisheries bootstrap examples](specs/optimizer_bootstrap.md) now simulate survey indices and age compositions, refit all three parameters with each optional optimizer, and export complete diagnostics for 199 shared datasets. They validate intervals against independent reduced-model references and keep genuine limited runs and boundary stress fits separate from the bootstrap ensemble.

Next steps are independent scientific review, release licensing and metadata, then larger assessment coverage studies, adaptive grid expansion and richer assessment fitting. Stochastic recruitment now has explicit supplied-innovation and bias-correction conventions; feedback and random-effect fitting remain future work. The R maintainer address is a development placeholder and must be replaced before release.

# CSTAR development plan

## Purpose and scope

Build a documented, tested library of common fisheries stock assessment routines available in C++, R, Julia, and Python. This interpretation follows the repository's existing growth, recruitment, and selectivity headers.

The initial product is a library of reusable scientific routines. Complete assessment applications, graphical interfaces, data acquisition services, and management decision systems are later extensions. Comprehensive coverage should grow through explicit milestones rather than delay a usable first release.

Success means that each supported routine has an unambiguous mathematical definition, documented parameterization and units, domain checks, examples in all four languages, and verified numerical agreement across interfaces.

## Current repository

- `Growth.hpp` contains von Bertalanffy, an incremental update, Richards, and a function labeled Schnute.
- `Recruitment.hpp` contains several stock–recruitment relationships and alternative parameterizations.
- `Selectivity.hpp` contains logistic and double logistic functions, unfinished function bodies, and an empty size namespace.
- There is no build system, package structure, automated test suite, or substantive documentation yet.

Before expanding coverage, audit the existing equations and names against explicitly selected scientific definitions. In particular, confirm the intended Schnute parameterization and document every alternative recruitment parameterization. Recruitment and selectivity headers need their own required includes. Remove unfinished public functions or implement and test them before exposing them. Preserve existing working entry points through compatibility wrappers where practical; do not silently change scientific meaning.

## Architecture and language strategy

Maintain four native production implementations: a C++ library, an R package, a Julia package, and a Python package. Each package implements the scientific routines in its own language and can be installed and used independently. Share mathematical specifications, routine identifiers, numerical fixtures, and examples across the project.

1. **Shared scientific contract:** define equations, parameterizations, units, domains, dimensions, errors, and expected behavior in language-neutral specifications.
2. **Native mathematical kernels:** implement scalar and vector routines using each language's numerical idioms, with explicit parameters and no hidden state or randomness.
3. **Native public APIs:** provide appropriate argument handling, named outputs, documentation, and validation in each package. Keep scientific meanings consistent while allowing language-specific syntax and data structures.
4. **Scientific workflows:** compose native kernels for per-recruit analysis, projections, simulation, and small example assessments in each language.

Use C++ templates for generic numerical kernels; vectorized R operations for suitable array calculations; generic Julia methods and array operations; and NumPy-based Python operations. Choose dependencies during the initial prototype and document the minimum needed for each package. R, Julia, and Python packages must not depend on the CSTAR C++ implementation or require its build toolchain.

Deliver one routine across all four languages before starting the next module. Use a coverage matrix to track specification, implementation, tests, and documentation by language. A routine is complete only when every supported language passes its acceptance checks. Record any intentional differences in the specification rather than allowing silent divergence.

Maintain transparent independent reference calculations and analytic test cases. Cross-language agreement is useful evidence, but implementations translated from the same mistaken equation can still agree. Investigate automatic differentiation separately for each language and supported numeric backend; test compatibility before advertising it. Avoid forcing all languages to use the same optimization or differentiation framework.

## Routine inventory and delivery order

| Area | First release coverage | Subsequent coverage |
|---|---|---|
| Growth and size | von Bertalanffy, incremental growth, validated Richards and Schnute variants, length–weight relationships | Seasonal growth, age–length transition matrices, additional parameterizations |
| Recruitment | Beverton–Holt and Ricker, standard and equilibrium/steepness forms, constant recruitment | Shepherd, depensatory and Deriso forms; stochastic deviations and bias conventions |
| Selectivity and maturity | Logistic, double logistic, knife-edge, normal and double normal; age and length inputs | Splines, exponential logistic, nonparametric curves, time-varying parameters |
| Mortality and survival | Natural, fishing and total mortality; survival; competing fleet mortality | Time-varying mortality, multiple within-year periods, discard mortality |
| Catch equations | Baranov catch in numbers and biomass; multiple fleets | Catch inversion with bracketing, convergence diagnostics and infeasible-target handling |
| Population accounting | Numbers-at-age transitions, recruitment entry, plus groups, biomass, spawning biomass | Multiple sexes, areas and seasons; movement and length-based dynamics |
| Observation models | Abundance indices and catchability; age/length proportions; ageing error | Length composition mappings, selectivity/availability distinctions, richer survey timing |
| Statistical utilities | Normal and lognormal likelihoods, multinomial compositions, residuals | Dirichlet-multinomial, robust alternatives, correlated process deviations |
| Per-recruit analysis | Survivorship, yield and spawning biomass per recruit, SPR | Fleet-specific summaries and additional biological assumptions |
| Reference points | SPR-based fishing mortality targets | Equilibrium production and MSY-related quantities with explicit equilibrium assumptions |
| Projection and simulation | Deterministic age-structured projections, supplied recruitment scenarios | Stochastic projections, harvest control rules, simulation/estimation experiments |
| Estimation support | Parameter transformations, bounds, objective components | Gradients, optimizer adapters, identifiability diagnostics and example fitted assessments |

For every row, identify exact variants before implementation. Names such as “double normal,” “Schnute,” and “steepness” are insufficient specifications on their own. MSY routines need additional assumptions and must not be implemented as generic root finding without a defined population model.

## Scientific and API specification

Create a routine registry containing: stable identifier, equation, scientific source and edition/page where available, parameterization, input units, valid domain, output units/shape, limiting cases, numerical algorithm, and examples. Verify sources when writing each specification; this plan does not select authoritative equation variants.

Set these conventions before implementing population dynamics:

- Age indexing and the meaning of the terminal plus group.
- Start/end-of-year abundance, recruitment timing, spawning timing, and survey timing.
- Mortality time units and within-year ordering of processes.
- Length and weight units; conversions must be explicit.
- Sex, fleet, area and year dimensions, including explicit mappings between language-specific array and indexing conventions.
- Selectivity normalization, maturity interpretation, and retention versus encounter probability.
- Lognormal mean/median parameterization, process-error bias adjustment, and likelihood constants.
- Behavior at zero abundance, zero mortality, empty inputs, missing values, and invalid parameters.

Use consistent scientific names and parameter meanings across languages while following each language's packaging conventions. Do not permit R recycling or implicit broadcasting to change calculations accidentally. Define supported scalar/vector combinations explicitly.

Public APIs should validate inputs and return useful errors. Numerical solvers must return convergence status, iterations and relevant residuals. Map the same invalid-input categories to idiomatic exceptions or errors in each language. Numerical tolerances should be justified by routine and scale, not set as one global threshold.

## Proposed repository layout

```text
packages/cpp/          C++ library, CMake configuration and native tests
packages/R/            Native R package and tests
packages/python/       Native Python package and tests
packages/julia/        Native Julia package and tests
specs/                 Mathematical definitions and API conventions
reference/             Independent reference calculations
tests/fixtures/        Shared numerical inputs and expected outputs
tests/parity/          Cross-language result comparison tooling
examples/              Equivalent workflows in all four languages
benchmarks/            Per-language performance and allocation measurements
docs/                  User guide, developer guide and release notes
```

Store shared fixtures in a documented portable format, with explicit dimensions, units and floating-point tolerances. Keep generated results and build artifacts separate from maintained scientific code. Package-local tests should run independently; project-level parity checks should execute all four implementations against the same fixtures.

## Development phases and acceptance gates

### Phase 0 — Scope and specification (1–2 weeks)

Inventory existing routines; choose the first-release variants; document conventions; establish the routine registry; select license, contribution rules and supported language/platform versions. Record the native implementation strategy and define the coverage matrix for all four languages.

**Gate:** agreed first-release inventory and reviewed specifications for growth, recruitment and selectivity.

### Phase 1 — Infrastructure and native implementation prototype (3–4 weeks)

Set up CMake for C++, independent header compilation checks, native unit tests, formatting, continuous integration and all four package skeletons. Implement one growth routine independently in each language. Validate clean installations and compare shared fixtures. Record numeric type, array, dependency and error-handling decisions. Prove that each package installs and tests without building the other packages.

**Gate:** all four native packages install and execute the same specified routine in CI; C++ headers compile independently; no unfinished public functions ship.

### Phase 2 — Biological kernels (5–7 weeks)

Audit and implement first-release growth, length–weight, recruitment, selectivity and maturity routines. Add parameter conversions where their domains are well defined, vector interfaces, boundary behavior and examples. Provide compatibility wrappers for retained legacy names.

**Gate:** every released kernel has a specification, independent expected results, boundary tests and cross-language parity checks.

### Phase 3 — Dynamics and observation routines (6–9 weeks)

Implement survival, mortality, catches, cohort transitions, plus groups, spawning biomass, indices and basic likelihoods. Compose these into a small deterministic age-structured example shared by all four languages.

**Gate:** cohort and catch accounting checks pass, fleet catches reconcile with total removals, and the integrated example agrees across languages.

### Phase 4 — Per-recruit analysis and projections (5–7 weeks)

Implement per-recruit calculations, SPR targets, deterministic projections and solver diagnostics. Add deliberately infeasible targets and nonconvergence examples. Keep equilibrium/MSY extensions behind separately reviewed specifications.

**Gate:** reference cases and limiting behavior pass; solvers report failure clearly; projections are reproducible with documented timing assumptions.

### Phase 5 — Release preparation (3–4 weeks)

Complete API documentation, worked examples, package metadata, installation guides, benchmarks and migration notes. Review scientific coverage and package interfaces. Produce installable release artifacts and a release candidate. Registry publication follows owner approval and credential availability.

**Gate:** clean installations pass on supported platforms, all release checks pass, and a reviewer can reproduce the examples from release artifacts.

These estimates total approximately 23–33 weeks for a focused first release with an experienced primary developer and regular scientific review, including four native implementations. They are planning estimates, not commitments; revise them after measuring the first routine across all four languages in Phase 1. Advanced estimation and spatial models require additional milestones.

## Validation strategy

- **Independent numerical cases:** analytically calculable cases and separately implemented reference calculations, with provenance. Cross-language agreement alone cannot establish correctness because all implementations may reproduce the same specification or translation error.
- **Properties and limits:** monotonicity where appropriate, bounded selectivity, recruitment parameterization identities, growth update consistency, zero-mortality catch limits, cohort mass balance and plus-group behavior.
- **Boundary and failure cases:** zeros, extreme parameters, invalid domains, overflow/underflow, non-finite values, empty arrays and shape mismatches.
- **Cross-language parity:** shared fixtures and identical model assumptions, checked with documented absolute and relative tolerances.
- **Integration:** tiny deterministic populations with hand-checkable annual transitions and multi-fleet catches.
- **Reproducibility:** deterministic kernels first. For stochastic routines, test common supplied innovations for exact scenario parity; native RNGs may be reproducible within a language without producing identical streams across languages.
- **Packaging and performance:** clean builds, installed-package tests, C++ sanitizers, representative vector workloads and allocation checks. Establish baselines before setting performance budgets.
- **Scientific review:** review each module's equations and assumptions before declaring it stable. Record unresolved questions as release blockers for affected routines.

## Risks and controls

| Risk | Control |
|---|---|
| Different definitions share the same name | Explicit equation identifiers and reviewed parameterization documentation |
| A shared bug appears correct in every language | Independent references, analytic cases and scientific review |
| Numerical instability or singular boundaries | Stable algebra, explicit limiting cases and stress tests |
| Template code fails with differentiation types | Dedicated compatibility tests and narrowly stated support |
| Native implementations drift in behavior or coverage | Coverage matrix, shared contracts, parity CI and coordinated routine releases |
| Four packages multiply maintenance and installation work | Minimal dependencies, package-local tests and clean installation CI |
| Scope expands into complete assessment frameworks | Versioned inventory, gated milestones and separate extension proposals |
| Reparameterization breaks existing results | Compatibility wrappers, migration notes and regression fixtures |

## First implementation backlog

1. Confirm the first-release fisheries routine inventory; use four native implementations as the agreed language strategy.
2. Write the scientific conventions and routine-specification template.
3. Audit the existing headers and record equation/parameterization questions.
4. Establish all four package test runners and the C++ build; compile/test every C++ header independently.
5. Implement and document one growth routine natively in each package.
6. Add independent fixtures and parity testing to CI.
7. Complete and review the biological-kernel module before adding dynamics.

## Ongoing maintenance

A scientific change starts with an updated specification and fixtures, followed by implementations and tests in every affected language. Track progress in the coverage matrix and release the updated routine only after parity checks and scientific review pass. Language-specific packaging fixes may ship independently when scientific behavior is unchanged. Version the shared specification and record the implemented specification version in each package release. Assign a maintainer for each language and a reviewer for the scientific contract; one person may fill multiple roles initially.

## Implementation progress — life-history module

Version 0.2.0 implements 22 native life-history routines per language: growth and inverse growth, allometry and fecundity, maturity, mortality/survival conversions and normal/lognormal age–length keys. The exact inventory and domains are in `specs/life_history.md`; `specs/coverage.csv` tracks all four languages. Recruitment and selectivity remain separate upcoming modules.

C++, R, Julia and Python suites validate 101 shared life-history numerical cases, 72 invalid-input cases, and 10 original-growth fixtures, plus identities, limiting cases, probability sums and integrated examples. Independent high-precision fixture generation is committed under `reference/`. Python wheel installation, R package installation, and examples in all four languages have been exercised locally. CI configuration runs the four native suites; hosted CI and the full supported platform/version matrix have not been exercised here.

Scientific review, final licensing/maintainer metadata and release distribution remain open gates. This work advances the biological module and package infrastructure without marking the whole release plan complete.

## Implementation progress — recruitment module

Package version 0.3.0 adds nine deterministic recruitment routines natively in all four languages: constant, standard and steepness Beverton–Holt, standard/equilibrium/steepness Ricker, powered depensatory Beverton–Holt, Shepherd and Deriso–Schnute. Exact parameters and legacy-header findings are in `specs/recruitment.md`.

The module has 142 independently generated reference cases and 106 rejection cases, with native tests of equilibrium and steepness identities, equivalent parameterizations, unit scaling, limiting shapes and integration with life-history calculations. Existing life-history coverage remains in the common test runner. Stochastic deviations, lognormal bias adjustment, parameter estimation and recruitment timing stay outside this deterministic module and require separate specifications. Independent scientific review remains open.

## Implementation progress — selectivity module

Package version 0.4.0 adds eight native routines per language: logistic, x50/x95 logistic, product double logistic, Gaussian normal, joined-limb double normal, linearly interpolated tables, explicit grid evaluation and sampled-maximum normalization. Exact parameterizations and endpoint rules are in `specs/selectivity.md`. Scalar curves are reusable for age and length; raw table values and grid outputs are preserved unless normalization is requested.

Shared coverage adds 52 scalar reference cases, 66 scalar rejection cases and 45 vector cases, with independent Decimal fixture generation. Native property tests cover shapes, tails, normalization, endpoints, coordinate scaling, grid order, duplicate grid points and invalid callbacks. Previous life-history and recruitment tests remain in the common regression runner. Root legacy selectivity equations are retained with a required math include and corrected slope documentation; unfinished root placeholders are not exposed by the new packages.

Splines and additional plateau/tail-controlled parameterizations remain later extensions with separate specifications. Independent scientific review remains open.

## Implementation progress — mortality, catches and population accounting

Package version 0.5.0 adds eleven native routines per language for total mortality, surviving abundance, Baranov catch numbers/biomass, competing mortality partitions, fleet-by-age fishing rates, annual age transitions, total/spawning biomass, annual results and deterministic fixed-input projections. The chronology, one-year age classes, spawning fraction, recruitment boundary, fleet matrix order and terminal plus-group conventions are defined in `specs/population.md`.

Independent fixtures add 155 scalar reference cases, 40 rejection cases and eight projection scenarios with 255 field/output checks. Native tests check per-age count balance, multi-fleet reconciliation, weighted catches, boundary recruitment/outflow accounting, one-class and zero-fleet cases, dimensional validation and nonmutation. Earlier modules remain in the common regression runner. Integrated examples in all four languages connect the biological kernels and two-fleet selectivity to a five-year projection with explicitly supplied recruitment.

The first projection engine deliberately uses fixed biology and fishing matrices; time-varying annual models can call the single-year step directly. Observation models, catch inversion, per-recruit quantities, SPR targets and equilibrium reference points remain subsequent work. Independent scientific review, release licensing and final metadata are still open gates.

Local installation checks passed for the version 0.5.0 Python wheel and R package. All four integrated population examples passed their accounting assertions; the C++ example also compiled with strict warnings enabled. Hosted CI and the full supported platform/version matrix remain unverified locally.

## Implementation progress — per-recruit analysis and SPR targets

Package version 0.6.0 adds five native routines per language: equilibrium numbers per annual recruit, fleet-specific per-recruit summaries, fractional spawning potential ratio, fixed-fleet-mix SPR/yield curves and bounded SPR target bisection. The exact equilibrium and plus-group assumptions, fleet mix, target units, solver tolerances and diagnostic statuses are in `specs/per_recruit.md`.

Independent direct Decimal references cover 10 per-recruit models with 130 field comparisons, 12 equilibrium cases, three curves with 15 field comparisons and 11 target cases using analytic or constructed roots. Native tests verify stationarity, unit-recruit accounting, fleet reconciliation, scaling, monotonic SPR and solver failures. Agreement with a 300-year annual projection independently connects the per-recruit implementation to the existing population engine. All preceding modules remain in the common regression runner.

Undefined immortal terminal plus groups and invalid unfished reproductive baselines are rejected. Solver results explicitly distinguish convergence, absent brackets, iteration exhaustion and insufficient fishing-bracket precision. No automatic bracket expansion, recruitment fitting, yield maximization or MSY calculation is included. Independent scientific review remains an open gate.

## Implementation progress — fixed-abundance catch inversion

Package version 0.7.0 adds three native routines per language: forward catch at a fishing scale, catch curves on an explicit grid, and bounded total-catch inversion in numbers or biomass. Fixed starting abundance, mortality, age weights, fleet proportions, duration, physical limits and diagnostic semantics are defined in `specs/catch_inversion.md`. Fleet proportions scale mortality, not realized catch allocation.

Independent direct Decimal fixtures cover 12 forward models with 156 field comparisons, five curves with 25 field comparisons, and 19 solver cases with analytic or constructed roots and failure expectations. Native tests recover known rates in both metrics, reconcile fleet/age catches, verify annual-step consistency and time scaling, and check shape/domain errors and nonmutation. All earlier modules remain in the common regression runner.

The solver separates physical-limit violations, absent brackets, non-identifiable zero curves, insufficient bracket precision and exhausted iterations. Bounds are never automatically expanded, and the catch residual criterion alone does not override physical-limit or structural-flatness diagnostics. Observation models, likelihoods, stochastic recruitment and estimation workflows remain subsequent work. Independent scientific review and final release metadata remain open gates.

## Implementation progress — observation models and likelihoods

Package version 0.8.0 adds eight independently implemented routines per language for survey indices, normalized age compositions, full normal/lognormal/multinomial likelihoods and signed residual diagnostics. The exact timing, arithmetic mean versus median contract, probability normalization tolerance, count limits, constants and infinite-output semantics are in `specs/observations.md`. Each package now exposes 66 public routines.

Independent Decimal fixtures include 74 scalar cases, 11 survey scenarios with 77 output fields, 10 composition cases and 24 multinomial cases with 70 residual fields. A stable multinomial calculation retains factorial constants even near a trillion-count mode. Four worked examples use common stored innovations to simulate and score normal/lognormal surveys and multinomial age samples along an annual population trajectory. All earlier modules remain in the common regression runner.

Overdispersed composition likelihoods, ageing error, stochastic recruitment, optimizer integration, automatic differentiation and uncertainty estimation remain future modules. Independent scientific review, final release metadata and licensing remain open gates.

Local verification passed: all eight C++ test targets, 37 Python test methods, the complete R suite and all Julia test sets (including 846 observation assertions). Python wheel and R installation checks confirm 66 exports. All four observation examples pass their simulation/scoring assertions and agree numerically; the C++ example compiles with strict warnings. R documentation checks pass. Hosted CI and the full platform/version matrix remain unverified locally.

## Implementation progress — Dirichlet–multinomial observations

Package version 0.9.0 adds three native routines per language: full Dirichlet–multinomial NLL, variance-matched effective sample size and marginal count residual diagnostics. Total concentration theta sets category parameters theta*p, independently of sample size. Each package exposes 69 public routines. The probability boundaries, variance definition and linear-work likelihood cap of one million counts are explicit in `specs/overdispersion.md`; diagnostics and effective sizes retain the 2^53-1 exact count limit.

Independent 900-digit Decimal log-gamma references cover 48 likelihood/domain cases, 330 diagnostic fields and 37 effective-sample-size cases. Native property checks cover normalization over count simplices, category aggregation, permutation invariance and the multinomial limit. Four worked examples use shared uniform innovations and Polya urn reinforcement to generate genuinely overdispersed age compositions along the existing five-year survey trajectory. All preceding modules remain in the common regression runner.

Ageing-error matrices, concentration estimation, optimizer integration, automatic differentiation and efficient likelihoods beyond the initial sample cap remain future work. Independent scientific review and final release metadata remain open gates.

Local verification passed: all nine C++ targets, 40 Python test methods, the complete R suite and all Julia test sets (including 1920 Dirichlet–multinomial assertions). The four Polya urn examples agree numerically and pass their assertions; the C++ example compiles with strict warnings. Python wheel and R installation checks confirm 69 exports, and R documentation checks pass. Hosted CI and the full platform/version matrix remain unverified locally.

## Implementation progress — ageing error and observed age bins

Package version 0.10.0 adds five independently implemented routines per language: conditional matrix validation, normal reading-error construction, expected-amount mapping, observed-age compositions and successive matrix composition. Each package exposes 74 routines. True-age rows, observed-bin columns, absorbed tails, zero-SD edge placement, row probability tolerances and plus-group responsibilities are specified in `specs/ageing_error.md`.

Independent 120-digit Decimal matrix arithmetic and Gaussian integral series generate 90 shared cases (32 valid, 58 rejections). Native properties check direction, conservation, sequential/composed equivalence, associativity, composition scaling, unit/translation invariance and nonmutation. Four integrated examples map six true-age classes through biased readings and aggregation to bins 1,2,3,4+, simulate observed multinomial counts with shared uniforms, and score them. An observed-scale Dirichlet–multinomial score is an explicit alternative model, not an assertion of family preservation under latent-age misclassification.

Empirical reader-matrix estimation, inverse age correction, missing-read selection, correlated readers and latent-DM misclassification likelihoods remain separate work. Parameter transformations, estimation integration and stochastic recruitment remain future modules. Independent scientific review and final release metadata remain open gates.

Local verification passed: all ten C++ test targets, 43 Python test methods, the complete R suite and all Julia test sets (including 472 ageing-error assertions). Python wheel and R installation checks confirm 74 exports and successful ageing-error/likelihood integration. All four ageing-error examples pass and agree numerically; the C++ example compiles with strict warnings. R documentation checks and whitespace checks pass. Hosted CI and the full supported platform/version matrix remain unverified locally.

## Implementation progress — parameter transforms and named objectives

Package version 0.11.0 adds seven native routines per language: log/exp positive transforms, bounded logistic transforms and inverses, explicit scalar log Jacobians, and named/weighted objective assembly. Each package exposes 81 routines. Open-boundary representability, inverse distances, infinity and zero-weight rules, compensated objective totals and the distinction between MLE reparameterization and density Jacobians are specified in `specs/estimation.md`.

Independent 800-digit Decimal fixtures cover 101 transform/domain cases, 26 objective-accounting cases and a noiseless synthetic fitting benchmark. Native checks cover round trips, finite-difference Jacobians, extreme scales, cancellation, infinite terms, labels, dimensions and nonmutation. Four examples connect selectivity, a survey, ageing error and full normal/multinomial likelihoods, then recover known catchability and selectivity midpoint with an example-local nested golden-section search. This is a small recovery demonstration rather than a public optimizer API or uncertainty analysis. All four native regression runners include this recovery check.

General optimizer adapters, gradients, automatic differentiation, parameter schemas, uncertainty estimates, priors and stochastic recruitment remain future modules. Independent scientific review and final release metadata remain open gates.

Local verification passed: all 12 C++ test targets (including synthetic recovery), 48 Python test methods, the complete R suite and all Julia test sets (including 505 estimation assertions and recovery). All four recovery examples report catchability about 0.0200000001 and midpoint about 3.000000006 with matching named objective contributions. The C++ example compiles with strict warnings. Python wheel and R installation checks confirm 81 exports, transform/objective smoke checks and R documentation checks pass. Hosted CI and the full supported platform/version matrix remain unverified locally.

## Implementation progress — stochastic recruitment deviations

Package version 0.12.0 adds five native routines per language for supplied-innovation Gaussian log deviations, full density diagnostics/NLL, explicit marginal-moment scaling and combined stochastic recruitment. Rho zero gives independent deviations; stationary and fixed-initial conditional AR(1) starts are explicit. Sigma is innovation SD. Each package exposes 86 routines. Exact initialization, finite-output limits, sigma-zero simulation and conditional baseline interpretation are specified in `specs/stochastic_recruitment.md`.

Independent 800-digit Decimal closed-form AR sums and Gaussian/lognormal references cover 30 path/domain cases with 221 fields, 32 density/domain cases with 204 fields, and 21 scaling cases. Native tests recover innovations, reconcile density constants, check deterministic zero sigma, amount scaling, mean/median equivalence, conditional centering and nonmutation. Four integration examples share stored standard normal draws, compare independent and stationary AR recruitment, and verify next-boundary recruitment accounting in the five-year two-fleet population projection. All native regression runners include this projection check.

No RNG state, fitted bias-adjustment ramps, spawning lag, feedback convention, sum-to-zero constraint or random-effect integration is implicit. Time-varying process parameters, feedback models, recruitment-deviation fitting and general optimizer/uncertainty workflows remain subsequent modules. Independent scientific review and final release metadata remain open gates.

Local verification passed: all 14 C++ test targets (including stochastic projection), 54 Python test methods, the complete R suite and all Julia test sets (including 2896 stochastic-recruitment assertions and projection integration). All four projection examples agree numerically and pass innovation-recovery and annual accounting assertions; the C++ example compiles with strict warnings. Python wheel and R installation checks confirm 86 exports and successful path/density integration. R documentation and whitespace checks pass. Hosted CI and the full supported platform/version matrix remain unverified locally.

## Implementation progress — optimizer-independent fit diagnostics

Package version 0.13.0 adds four native routines per language for callback finite differences, analytic/numerical gradient comparison, closed-bound proximity and common fit reports. Each library exposes 90 routines and retains its existing standard-library-only dependency contract. Exact coordinate, tolerance, callback, missing-gradient and qualified-convergence semantics are in `specs/fit_diagnostics.md`. Backend status is preserved separately from independent objective/gradient checks.

Independent 800-digit Decimal and polynomial references cover 15 gradient-check cases, 17 bound cases, 12 finite-difference/domain cases and 19 fit-report/domain cases. Native tests check callback counts/exceptions, fresh outputs, incomplete and false-success reports, fixed/infinite bounds and canonical objective accounting.

Optional examples under `examples/optimizers` integrate SciPy L-BFGS-B, R stats::optim L-BFGS-B, Optim.jl LBFGSB and NLopt LD_LBFGS. They share a three-parameter five-survey noiseless recovery benchmark, compare analytic gradients, recover known parameters from three starts and verify deliberately limited runs remain non-converged. External dependencies and build environments are isolated; production package metadata, core CMake and the default regression runner do not depend on those optimizers.

Hessian uncertainty, KKT/projected diagnostics, parameter schemas, profiling and larger feedback assessments remain future work. Independent scientific review and final release metadata remain open gates.

Local verification passed: all 15 core C++ test targets, 57 Python test methods, the complete R suite and all Julia test sets (including 935 fit-diagnostic assertions). Python wheel and R installation checks confirm 90 exports; Python diagnostics also pass with site packages disabled. R documentation checks pass. All four optional optimizer examples recover the three known parameters from three starting points, pass independent gradient comparisons and reject deliberately limited runs. Verification used SciPy 1.18.1/NumPy 2.6.0, R stats::optim, Optim.jl 2.3.2 and NLopt 2.11.0; the C++ adapter compiles with strict warnings. External environments, downloads and builds remain under ignored build directories. Production dependency metadata and the default optimizer-free runner remain independent of those examples. Hosted CI and the full supported platform/version matrix remain unverified locally.

## Implementation progress — local Hessian uncertainty

Package version 0.14.0 adds four independent native routines per language: finite differences of gradient callbacks, checked covariance from NLL curvature, explicit delta-method propagation and Wald intervals. Each package exposes 94 routines without new production dependencies. Raw asymmetry, diagonal scaling, Cholesky pivots, condition/residual checks, failure statuses, Jacobian orientation and coordinate interpretation are specified in `specs/uncertainty.md`. Singular, indefinite or unusable curvature does not produce fabricated covariance.

Independent 800-digit Decimal inverse and polynomial references cover 25 curvature/domain cases, 12 delta/domain cases, nine interval/domain cases and nine Hessian/domain cases. Native properties check inverse identities, objective rescaling, identity propagation, callback isolation and failure semantics. All four optional optimizer examples now validate numerical curvature, working covariance, physical delta covariance and transformed intervals against independently calculated observed information at the known optimum.

These are local asymptotic quantities, not proof of identification, coverage or suitability of arbitrary weighted objectives. No ridge, pseudoinverse, support clipping, automatic fixed-coordinate deletion or optimizer dependency is introduced. Likelihood profiling is the next planned item; constrained information, coverage studies and integrated random-effect uncertainty remain future work. Independent scientific review remains pending.

Local verification passed: all 16 core C++ targets, 61 Python test methods, the complete R suite and all Julia test sets (including 602 uncertainty assertions). Python wheel and R installation checks confirm 94 exports; Python curvature checks also pass with site packages disabled. R documentation checks pass. All four optional optimizer examples validate Hessian, covariance, physical delta-method standard errors and transformed intervals from all three starts against independent references. The NLopt adapter compiles with strict warnings. No new production dependency is added. Hosted CI, broad platform/version coverage and independent scientific review remain unverified locally.

## Implementation progress — evaluated likelihood profiles

Package version 0.15.0 adds two native routines per language for profile-table validation and connected sampled likelihood-ratio intervals. Each package exposes 96 routines without new production dependencies. Exact reference anchoring, absolute NLL tolerance, better-minimum detection, rejected refits, nonmonotone/plateau handling and grid-limit semantics are specified in `specs/profiling.md`. Core routines do not optimize nuisance parameters or infer statistical calibration.

Independent Decimal fixtures cover 32 profile/domain cases with 240 profile fields and 200 interval fields, including disconnected samples and gaps. Native properties compare an analytically nuisance-minimized correlated quadratic to its fixed-nuisance slice, verify offset invariance and canonical copy semantics, and reject malformed inputs.

All four optional optimizer examples profile the selectivity midpoint with catchability/mortality re-fitted at each point, qualify only nuisance-coordinate reports, and compare accepted costs and crossings to exact independent binomial-profile references. Backend failures remain rejected; a naturally failed R refit outside the interval is preserved, and deliberately limited nuisance fits inside the component must block an endpoint. Endpoint interpolation error is checked separately from optimizer error. Existing multi-start and curvature checks remain active.

Adaptive grids, nuisance optimizer scheduling, root-refitted endpoints, complete confidence-set unions and calibrated coverage remain future work. Independent scientific review remains pending.

Local verification passed: all 17 core C++ targets, 63 Python test methods, the complete R suite and all Julia test sets (including 1531 profiling assertions). Python wheel and R installation checks confirm 96 exports and interval/gap behavior; Python also passes with site packages disabled. R documentation and whitespace checks pass. All four optional optimizer examples validate nuisance-refitted profiles against independent costs and endpoint references, and reject deliberately limited refits inside the interval. The R backend's rejected point at midpoint 3.72 remains explicit outside the bracketed local interval. The NLopt adapter compiles with strict warnings. Production dependencies remain unchanged. Hosted CI, the full supported platform/version matrix and independent scientific review remain unverified locally.

## Implementation progress — box-constrained first-order diagnostics

Package version 0.16.0 adds `box_gradient_diagnostics` to the fit-diagnostics module in each native implementation, bringing each package to 97 routines. It reports exact bound activity, fixed coordinates and signed minimization KKT residuals separately from raw gradients and backend convergence. Nearby interior points remain interior; infeasible parameters are rejected. The full contract and coordinate/scale limitations are in `specs/box_gradient.md`. No production dependencies are added.

Independent 800-digit Decimal feasible-direction references cover 25 valid cases, 300 output fields and 17 domain errors. Native properties check clipped quadratic minima, feasible descent at failing points, norm ordering, copy semantics and strict type validation. Tests exposed and fixed Julia bound validation that could promote a Boolean to an integer before rejecting it. All four optional optimizer examples also solve a known boundary optimum with raw gradient norm 4 and zero constrained residual, including a fixed coordinate.

This is a necessary first-order condition, not a second-order minimum certificate or constrained uncertainty calculation. Full-gradient fit-report semantics remain explicit and unchanged. General constraints, constrained curvature/calibration, adaptive profiling and coverage studies remain future work. Independent scientific review remains pending.

Local verification passed: all 18 core C++ targets, 65 Python test methods, the complete R suite and all Julia test sets (including 432 box-gradient assertions). Exact shared fixture comparisons pass across all four languages. The new C++ test also builds with -Wall -Wextra -Werror -pedantic. All four optional optimizer examples pass their boundary-optimum, existing recovery, curvature and profile checks. Python wheel and R installation checks confirm 97 exports; Python passes with site packages disabled, and R documentation checks plus the new help example pass. Coverage metadata has 97 unique implemented routines per language. Whitespace checks pass. Hosted CI, the supported platform/version matrix and independent scientific review remain unverified locally.

## Implementation progress — adaptive profile crossing refinement

Package version 0.17.0 adds `refine_profile_interval` in four independent native implementations, bringing each package to 98 routines. It bisects existing crossing brackets through caller-supplied qualified nuisance-refit callbacks. Absolute parameter accuracy, a shared total evaluation budget, lower-first ordering, precision limits, plateau equality and canonical augmented profile tables are explicit. Failed refits block a side; newly discovered better minima clear both endpoints. No production optimizer dependency is introduced. See `specs/adaptive_profiling.md`.

Declared dyadic traces/brackets and 800-digit Decimal costs provide 33 shared cases (23 valid returns, ten domain errors) with 644 expected fields. Native properties check independent quadratic roots, callback isolation/type errors, propagated exceptions, adjacent floats and spans whose subtraction overflows. All four optional optimizer examples preserve nuisance fit reports and compare refined midpoint crossings to exact binomial-profile roots at 1e-6 parameter accuracy. R adaptive callbacks use pgtol=1e-6, still stricter than the shared 1e-4 gradient qualification; original grid settings and rejected points remain explicit. No failed backend code is reclassified.

Grid expansion, complete confidence-set unions, root continuation/warm-start scheduling, calibrated coverage and constrained statistical inference remain future work. Numerical accuracy is conditional on continuous, accurately minimized profiles. Independent scientific review remains pending.

Local verification passed: all 19 core C++ targets, 67 Python test methods, the complete R suite and all Julia test sets (including 732 adaptive-profile assertions). The new C++ test also compiles with -Wall -Wextra -Werror -pedantic. A final targeted Julia regression passes after an explicit-lambda compatibility cleanup. All four optional optimizer examples recover refined endpoints approximately [2.661648865, 3.359261169] using 30 additional nuisance refits, with bracket widths <=1e-6 and independent exact-root agreement within 1e-6. Python wheel and R installation checks confirm version 0.17.0, 98 exports, refined-root accuracy and failure handling; Python passes with site packages disabled. R documentation and the new help example pass. Coverage metadata contains 98 unique implemented routines per language. Whitespace checks pass. Production dependency metadata remains optimizer-free. Hosted CI, broad platform/version coverage and independent scientific review remain unverified locally.

## Validation progress — finite-sample profile-interval coverage

After committing and pushing the 0.17.0 implementation, the next validation increment adds four dependency-free native coverage examples, frozen simulated count histograms and independent exact binomial references. Production package versions and the 98-routine registry remain unchanged. Six scenarios cover n=20/100 and true first-age-bin probabilities 0.05/0.3/0.5, with 10,000 independent samples each.

The generator enumerates every possible count with 100-digit Decimal likelihoods, probability masses and 150-step analytic LR root bisection. Fixtures contain 366 scenario/count cases and 36 summary fields. Each native example checks every boundary, full log probability, LR increment, membership decision, frequency total and summary. A cache keyed only by the observed-data/interval controls evaluates 122 distinct intervals; no true-parameter information enters interval fitting. Physical endpoints are included only through an explicit finite-likelihood LR-set check in the example, never by changing core grid-limit or failed-refit semantics.

Exact model coverage spans approximately 93.47% to 98.41% across these nominal 95% scenarios. Observed coverage and exact-model Monte Carlo standard errors are reported separately; no assertion equates numerical endpoint convergence with statistical calibration. The model is an independent two-bin composition with no nuisance parameters, not a full stock assessment or overdispersed/dependent-sample validation. See `specs/profile_coverage_study.md` for equations, seeds, reproducibility and results. Larger simulation/estimation experiments and independent scientific review remain future work.

Local verification passed: all 20 C++ targets, 68 Python test methods, the complete R suite and all Julia test sets, including the new coverage integrations. All four native examples agree on all six summaries, 122 distinct intervals and 5374 callback evaluations. The C++ study compiles with -Wall -Wextra -Werror -pedantic; Python runs with site packages disabled. Regenerating all four coverage fixture files produces identical hashes. Whitespace checks pass. Production sources, package versions, routine exports and runtime dependency metadata remain unchanged by this validation increment, so package installation checks from 0.17.0 remain applicable. The preceding implementation was committed and pushed as 5276047; this subsequent coverage increment is left uncommitted for the next checkpoint. Hosted CI for these new changes, broad platform coverage and independent scientific review remain pending.

## Implementation progress — supplied-fit bootstrap intervals and parametric coverage

The validated LR coverage study was committed and pushed as 18c1a60. Package version 0.18.0 then adds `bootstrap_interval` independently in all four languages, bringing each package to 99 routines. The routine summarizes supplied accepted/rejected scalar fits with percentile/basic intervals, sample SD, bias and bias Monte Carlo SE; it generates no draws, calls no optimizer and adds no production dependency. Missing rejected estimates remain explicit, partial reports retain failure counts, and insufficient successes provide no interval. Basic endpoints are never clipped. See `specs/bootstrap.md`.

Independent 800-digit Decimal references cover 31 cases (18 valid reports, 13 input/output errors) and 306 expected fields. Native properties check affine transformations, permutation, separate copies, quantile conventions, missing failures and strict types. Extreme-output overflows fail explicitly; scaled moments retain tiny and large representable statistics.

Four parametric bootstrap examples reuse the existing six binomial scenarios and outer counts. They consume 1999 supplied bootstrap datasets for each of 122 observed count states (243878 fits), use analytic constrained MLE refits, and compare both methods with independently enumerated limiting bootstrap distributions and LR coverage. Independent fixtures include 2885 histogram cells, 244 method reports, 732 coverage decisions and 108 summary fields. Exact outer coverage is conditional on frozen finite-B ensembles and is kept distinct from limiting-bootstrap coverage, outer simulation MC error and per-dataset bias MC error. Injected partial/all-failed demonstrations are separate from the coverage calculations.

Boundary degeneracy is retained: for n=20,p=0.05, bootstrap coverage is only about 64%, despite all analytic fits succeeding. The study does not claim bootstrap universally improves calibration. It introduces no studentization, BCa, data-calibrated cutoff, nonlinear support transformation, numerical optimizer scheduling or hidden randomness. See `specs/bootstrap_coverage_study.md`. Independent scientific review and broader stock-assessment validation remain pending.

Local verification passed: all 22 C++ targets, 71 Python test methods, the complete R suite and all Julia test sets (including 695 bootstrap-summary assertions). All four new parametric-bootstrap examples agree on 122 datasets, 243878 supplied refits, both interval methods, conditional/limiting coverage and injected partial/insufficient-success accounting. Core and example C++ builds pass -Wall -Wextra -Werror -pedantic. Both bootstrap fixture generators reproduce identical file hashes. Python wheel and R installation checks confirm version 0.18.0, 99 exports, both methods, failure handling and mixed-scale numeric cancellation; Python and its coverage example run with site packages disabled. R documentation and the new help examples pass. Coverage metadata has 99 unique implemented routines per language, with no new production dependency. Whitespace checks pass. The preceding coverage checkpoint is pushed as 18c1a60; the new bootstrap increment remains uncommitted. Hosted CI for this increment, the supported platform/version matrix and independent scientific review remain pending.

## Validation progress — numerical fisheries-model bootstrap refits

The 0.18.0 bootstrap implementation and binomial study were committed and pushed as f1f13b7. This subsequent example/validation increment keeps the package versions, 99 production routines and dependency metadata unchanged. SciPy, R stats::optim, Optim.jl and NLopt now simulate and numerically refit 199 shared datasets from their qualified original fisheries benchmark fit. Survey times, index SD, age sample sizes and reading-error matrix stay fixed; all three physical parameters are re-estimated.

An independent 80-digit Decimal generator supplies 995 standard-normal/uniform pairs and data checks, 199 reduced-model fit/objective references, six full-ensemble summary rows and a separate mortality-bound stress optimum. Native data generation uses the actual fitted anchor. Independent references invert the pooled composition probability and profile the normal amplitude to a bounded one-dimensional mortality problem; they never import CSTAR or the four numerical optimizers. A new optimizer-free Python regression verifies the supplied data, reduced-reference objectives/first-order conditions and summary propagation.

Acceptance retains backend convergence and objective checks, then applies the existing box-gradient diagnostic without rewriting the full-gradient fit report. Rejected fits remain recorded and conditional reference comparisons use their native acceptance mask; there is no oracle filling or retry policy. In tested runs all 199 bootstrap fits pass on all four backends. A genuinely limited replay is rejected, and a separate constant-index boundary fit is accepted through a small constrained residual while its raw gradient remains nonzero. Both controls are excluded from the bootstrap ensemble.

Each adapter exports 202 complete records under ignored build/examples: original reference, 199 bootstrap fits, limited replay and boundary stress. A standard-library-only cross-backend checker reconstructs the data/likelihood, verifies gradients, constraints, accounting and accepted estimates, and exports interval/bias/SE comparisons. B=199 and one original dataset do not establish statistical coverage or precise tail quantiles. See `specs/optimizer_bootstrap.md`. Independent scientific review and broader assessment calibration remain pending.

Local verification passed: all 22 core C++ targets, 72 Python test methods, the complete R suite and all Julia test sets. The new Python fixture/model regression also passes with site packages disabled and imports neither SciPy nor NumPy. All four optional optimizer examples pass their original recovery/curvature/profile checks plus 199 bootstrap refits, a genuinely rejected limited replay and the independently referenced active-mortality-bound stress fit. All 199 ensemble fits are accepted on each verified backend; raw failures would remain visible rather than be filled. The NLopt adapter builds with -Wall -Wextra -Werror -pedantic. The standard-library cross-backend checker validates all four 202-record CSVs, reconstructed full objectives, raw/constrained gradients, status policy, independent accepted-fit references and conditional summaries; it writes a 24-row comparison table. The independent generator reproduces identical hashes for all five fixture files. Whitespace checks pass. Production sources, package versions, exports and runtime dependency metadata remain unchanged from 0.18.0, so no new package installation is required for this example increment. The bootstrap checkpoint is pushed as f1f13b7; these subsequent optimizer-example changes remain uncommitted. Hosted CI for this increment, broader platform coverage and independent scientific review remain pending.

# Scientific conventions

CSTAR implements fisheries stock assessment routines independently in C++, R, Julia, and Python. Scientific behavior is specified here and in individual routine specifications. Language packages must work independently.

Initial numeric support is finite double-precision real scalars. Scalar routines do not recycle or broadcast; age–length keys, selectivity grid/table operations, and population operations explicitly accept vectors or matrices. Ages and growth rate must use reciprocal time units; lengths use one consistent unit. Mathematical age may be fractional and is distinct from a language array index.

Public routines reject non-finite inputs and invalid domains using native errors. Unless a module specifies stricter or domain-specific tolerances, cross-language comparisons use absolute tolerance 1e-12 plus relative tolerance 1e-12 times the absolute expected value. Later routines must justify changes to these tolerances. Distribution bounds may be infinite as specified in the life-history contract. Automatic differentiation, implicit vectorized scalar calls, missing values and internally generated random draws are not yet supported contracts. Supplied-innovation stochastic recruitment is defined separately. See life_history.md for stricter probability test tolerances.

Population timing, terminal plus groups and fleet dimensions are defined in population.md. Full likelihood constants, mean/median parameterizations, strict missing-value handling and infinite objective/residual exceptions are specified in observations.md. Package releases will identify the scientific specification version they implement; life-history specification 0.2.0, recruitment specification 0.3.0, selectivity specification 0.4.0, population specification 0.5.0, per-recruit specification 0.6.0, catch-inversion specification 0.7.0, observation specification 0.8.0, overdispersion specification 0.9.0, ageing-error specification 0.10.0, estimation specification 0.11.0, stochastic-recruitment specification 0.12.0, fit-diagnostic specification 0.13.0, uncertainty specification 0.14.0, and profiling specification 0.15.0 are implemented in package version 0.15.0.

Dirichlet–multinomial concentration, variance inflation, effective sample size and the initial likelihood sample-size cap are defined in overdispersion.md. The diagnostics retain the existing exact count limit.

Ageing-error matrices use true-age rows and observed-bin columns. Their full-assignment, normal-tail, deterministic-edge and successive-classification contracts are defined in ageing_error.md.

Open parameter transforms, explicit log Jacobians and named objective accounting are defined in estimation.md. Transform Jacobians are not inserted automatically into maximum-likelihood objectives.

Stochastic recruitment uses supplied innovations, innovation-SD parameterization, explicit stationary/conditional initialization and marginal mean/median scaling as defined in stochastic_recruitment.md. Deviation densities and recruitment-amount densities are distinct targets.

Core fit diagnostics use standard libraries only. Optional external optimizer examples remain isolated from production dependencies and default tests; coordinate and qualified-convergence contracts are in fit_diagnostics.md.

Local curvature, numerical Hessian callbacks, inverse checks, delta-method orientation and coordinate-specific Wald intervals are defined in uncertainty.md. No regularization or uncertainty calibration is implicit.

Evaluated likelihood profiles, accepted-refit gaps, NLL increments and connected sampled interval semantics are defined in profiling.md. Nuisance optimization and interval calibration remain explicit caller responsibilities.

Box-constrained first-order diagnostics (0.16.0) use exact active bounds in the supplied gradient coordinates; nearby interior points are not snapped. Fixed coordinates have no feasible motion. First-order stationarity is separate from backend convergence, minimum certification and statistical uncertainty. See box_gradient.md.

Adaptive profile refinement (0.17.0) uses qualified nuisance-refit callbacks to bisect existing crossing brackets. The absolute parameter-width tolerance differs from the NLL baseline tolerance. Budgets are shared, lower side first; failures block a side and a better minimum invalidates both endpoints. Statistical calibration and full confidence-set discovery remain explicit caller concerns. See adaptive_profiling.md.

Bootstrap summaries (0.18.0) accept supplied refit estimates and explicit flags without simulation or optimization. Percentile/basic intervals use linear quantiles; basic bounds are not clipped. Sample SE, estimated bias and bias Monte Carlo SE have separate meanings. Rejected/missing fits remain counted; partial intervals condition on successful fits and do not certify confidence coverage. See bootstrap.md and bootstrap_coverage_study.md.

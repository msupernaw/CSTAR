# Recruitment — scientific specification 0.3.0

Nine native deterministic scalar routines are available in C++, R, Julia and Python. They compute recruits from the supplied spawning biomass, spawning abundance or egg production. The caller must use a consistent stock unit and define recruitment age and the lag from spawning to recruitment. These functions do not fit parameters, advance time, add recruitment deviations, or apply lognormal bias corrections.

## Common contract

Inputs must be finite real scalars, converted to double precision. Python, R and Julia reject logical, complex and vector arguments. C++ uses ordinary conversions to `double`. `spawning` is nonnegative. Parameters are validated even when spawning is zero. Invalid domains and unrepresentable result overflow raise `std::invalid_argument`, `ValueError`, an R error, or Julia `ArgumentError`. Numerical underflow to zero is allowed.

For equilibrium forms, require `r0 > 0`, `phi0 > 0`, and a finite positive representable product `S0 = r0*phi0`. This explicit constraint rejects overflow or underflow in the equilibrium stock scale. `r0` is unfished equilibrium recruitment; `phi0` is unfished spawning stock per recruit, not spawning stock itself. Constant recruitment permits zero; other models require positive alpha or r0.

## Inventory and exact parameterizations

| Routine and argument order | Equation | Parameter domains and meanings |
|---|---|---|
| `constant_recruitment(r0)` | `R = r0` | `r0 >= 0`; stock-independent baseline, with no spawning argument |
| `beverton_holt(alpha, beta, spawning)` | `R = alpha*S/(beta+S)` | `alpha > 0` is maximum recruitment; `beta > 0` is the half-maximum spawning stock |
| `beverton_holt_steepness(r0, phi0, h, spawning)` | `R = 4*r0*h*S / ((1-h)*S0+(5*h-1)*S)` | `0.2 <= h < 1`; h is `R(0.2*S0)/r0` |
| `ricker(alpha, beta, spawning)` | `R = alpha*S*exp(-beta*S)` | `alpha > 0` is low-stock productivity; `beta >= 0` is inverse stock scale; beta=0 is linear |
| `ricker_equilibrium(r0, phi0, productivity, spawning)` | `R = (S/phi0)*exp(A*(1-S/S0))` | `productivity = A >= 0` is a dimensionless log compensation ratio, not alpha |
| `ricker_steepness(r0, phi0, h, spawning)` | Equilibrium Ricker with `A = log(5*h)/0.8` | `h >= 0.2`, with no upper bound of one |
| `beverton_holt_dep(alpha, beta, exponent, spawning)` | `R = alpha*S^c/(beta+S^c)` | `alpha > 0`, `beta > 0`, `exponent = c >= 1`; c=1 reduces to Beverton–Holt, c>1 is depensatory |
| `shepherd(alpha, beta, exponent, spawning)` | `R = alpha*S/(1+(S/beta)^c)` | `alpha > 0`, `beta > 0`, `exponent = c > 0`; alpha is low-stock productivity |
| `deriso(alpha, beta, shape, spawning)` | `R = alpha*S*(1-beta*c*S)^(1/c)` | `alpha > 0`, `beta >= 0`, finite `shape = c`; c=0 is defined by the Ricker limit |

In powered Beverton–Holt, **beta has units of stock raised to c**. The half-maximum stock is `beta^(1/c)`, not beta when c differs from one. Alpha always has recruitment units in Beverton–Holt variants. Ricker, Shepherd and Deriso alpha have recruits per spawning-stock unit. Beta has inverse stock units in Ricker/Deriso, but stock units in Shepherd. Exponents, A and h are dimensionless.

Beverton–Holt h=0.2 is the linear limiting form `R=S/phi0`; h=1 is excluded because it creates a discontinuous positive-stock limit and a zero-stock singularity. Ricker A=0 and h=0.2 also yield `R=S/phi0`. For both steepness forms, `R(S0)=r0` and `R(0.2*S0)=h*r0`. Ricker can overcompensate and h can exceed one; no artificial recruitment cap is imposed.

For positive Deriso c, require `beta*c*S <= 1`. Equality returns zero. Negative bases are rejected, including when a special integer exponent might otherwise return a real value; the biological model is not extended past its cutoff. For negative c the base is always positive. For c=0, return `alpha*S*exp(-beta*S)` exactly. Beta=0 gives the density-independent linear curve. For nonzero c near zero, a series for the logarithmic adjustment avoids cancellation and underflow in c*beta*S.

## Equivalent forms and verification identities

When `0.2 < h < 1`, the standard Beverton–Holt parameters are:

- `alpha = 4*h*r0/(5*h-1)`
- `beta = S0*(1-h)/(5*h-1)`

These finite-asymptote conversions do not apply at h=0.2. They are identities used in tests, not additional exported conversion functions.

Equilibrium Ricker maps to standard Ricker with `alpha=exp(A)/phi0`, `beta=A/S0`. Steepness follows directly by evaluating at S=0.2*S0: `h=0.2*exp(0.8*A)`. The conversion can overflow for extreme parameters even when an equilibrium evaluation is representable, so callers should evaluate the equilibrium form directly where appropriate.

Shepherd c=1 equals Beverton–Holt with `alpha_BH=alpha_Shepherd*beta_Shepherd` and `beta_BH=beta_Shepherd`. Deriso c=-1 with beta>0 equals Beverton–Holt with `alpha_BH=alpha_Deriso/beta_Deriso` and `beta_BH=1/beta_Deriso`.

## Numerical policy and validation

Implementations use logarithmic recruitment, stable logarithmic sums and log1p where necessary to avoid overflow of products, powers and denominators. Zero spawning is handled explicitly before taking its logarithm. Extremely large density penalties can yield zero recruitment without first producing NaN. No shared C++ implementation or foreign-function bridge is used.

`reference/generate_recruitment_fixtures.py` independently evaluates the equations with 420-digit Decimal arithmetic to resolve tiny nonzero Deriso shapes. It exports 35 significant digits for portable parsing, since some R decimal conversions fail on hundreds of digits. Common fixtures avoid an R parser rounding of a nearest-one decimal to exactly one; the public domain remains h<1. Tests compare against the shared expected values with absolute tolerance 1e-323 and relative tolerance 1e-12. These are numerical tolerances, not biological uncertainty estimates.

The 142 reference cases and 106 rejection cases cover zero stock, half-saturation, unfished equilibrium, 20%-stock steepness, linear limits, positive/negative/zero Deriso shape, invalid bases, nonfinite inputs, extreme scales and overflow. Native property tests cover parameterization equivalence, unit scaling, depensation limits, bounded/monotone Beverton–Holt behavior, Ricker's peak and a composed growth–weight–maturity–recruitment example.

## Legacy audit and provenance

The root `Recruitment.hpp` is retained with its original names, parameter ordering and numerical equations. It now includes `<cmath>` itself, and its documentation identifies the powered Beverton–Holt beta units and the meaning of Ricker A. Legacy routines do not acquire the new validation or zero-shape limit; use the new lowercase package routines for this specification. The new module implements every equation family present in that header plus constant recruitment and explicit Ricker steepness.

Sources checked for parameterizations include [FLCore's stock–recruitment model reference](https://flrproject.org/FLCore/reference/SRModels.html) for standard Beverton–Holt, Ricker and Shepherd, [Miller and Brooks (2021), equations 7–12](https://repository.library.noaa.gov/view/noaa/31558/noaa_31558_DS1.pdf) for equilibrium/steepness conventions, and the [Hydra model description](https://rdrr.io/github/andybeet/mshydradata/f/inst/rmd/create_documentation.Rmd) for the Deriso–Schnute equation. The powered Beverton–Holt variant comes from the existing CSTAR header with corrected interpretation of beta. Equations above are the precise implementation contract; independent scientific review remains pending.

# Mortality, catches and annual population accounting — specification 0.5.0

Eleven routines are implemented natively in C++, R, Julia and Python. They connect supplied biology, recruitment and fishing mortality into a deterministic annual age-structured model. They do not fit an assessment or infer missing rates, units or recruitment lags.

## Time, age and fleet conventions

- An abundance vector describes **the start of a year**, including recruits that already entered at that boundary. Values can be fractional expected numbers; no integer rounding is applied.
- Age classes are ordered and one year wide. The caller chooses the first age label. Array indices are not biological ages. Annual advancement always spans exactly one year; scalar mortality/catch routines separately support arbitrary nonnegative durations.
- Natural mortality M and all fleet fishing mortalities F are annual instantaneous rates, constant within the year. `Z[a] = M[a] + sum_f F[f,a]`. Fleets act simultaneously as competing lethal hazards, not sequentially on the remaining abundance.
- Spawning occurs at a supplied `spawn_time` in [0,1]. Zero means start of year before mortality; one means after annual mortality but before ageing. Weight and maturity at age are held constant within a year.
- Survivors age one class at the next boundary. The supplied recruitment enters the first class at that **next** boundary. No stock–recruit feedback or lag is inferred. To use a recruitment relationship, the caller must specify which spawning event produces which recruitment boundary.
- `plus_group=true` retains terminal survivors and adds survivors from the preceding age class. Otherwise terminal survivors leave the modeled age range as `terminal_outflow`; they are not classified as deaths or catches. A one-class plus group contains new recruits plus all existing survivors; a one-class non-plus model contains only the new recruits at the next boundary.
- The final plus group uses its supplied terminal weight, maturity and mortality for all older fish. Individual ages within that group are not tracked.
- Fleet matrices have **rows=fleets, columns=ages**. Projection abundance matrices have **rows=annual boundaries, columns=ages**. Age vectors must match column counts exactly. There is no recycling or implicit broadcasting.

This initial annual model has one population, fixed age-specific biology and no sex, area, movement, seasonal or discard compartments. Fishing mortality means lethal removals; catch is not automatically separated into landings, encounters, retained catch and dead discards. One weight vector is used for population, spawning and catch biomass. Fleet-specific catch weights require a future explicit extension.

## Input and numerical contract

Scalar inputs and numeric array elements must be finite nonnegative real values, converted to double precision. Python/R/Julia reject logical and complex numeric inputs; C++ uses ordinary conversions to double. Boolean flags must be scalar logical/Boolean in Python/R/Julia, while C++ uses ordinary bool conversions. Invalid domains, mismatched shapes, and unrepresentable output overflow raise native errors (`ValueError`, R error, `ArgumentError`, `std::invalid_argument`). Inputs are validated even when abundance, duration, weight or female fraction is zero. Inputs are not mutated.

Numeric age vectors are nonempty. Empty fleet-rate vectors and zero-row fleet matrices are allowed for unfished calculations. R and Julia represent the latter explicitly as a `0 x number_of_ages` numeric matrix. Python and C++ use an empty outer list/vector; consumers obtain the age count from the abundance vector. Nonempty fleet matrices must be rectangular with at least one age column. R/Julia reject zero-column matrices, including `0 x 0` matrices.

Units are explicit: M and F have reciprocal-time units matching duration; N is numbers; weight is mass per fish; biomass and catch biomass use that mass unit. No conversion to kilograms, tonnes or numbers in thousands is automatic. Maturity fractions and the scalar `female_fraction` lie in [0,1]. If N contains females only, use female_fraction=1. If it contains both sexes, a scalar female fraction assumes the same female share at every age.

Stable calculations use `expm1`, log-domain products and weighted logarithmic sums. At tiny exposure, a series for `(1-exp(-Z*dt))/(Z*dt)` preserves a representable catch even when the product Z*dt underflows. Underflow of the final result to zero is allowed. Catch biomass is evaluated jointly rather than multiplying an already rounded catch count: in extreme cases it can remain positive even when the count rounds to zero. These are two roundings of the same mathematical equation, not distinct biological definitions.

## Scalar and fleet routines

| Routine and parameter order | Definition and output |
|---|---|
| `total_mortality(natural, fishing_rates)` | M + sum of fleet rates; empty fleet vector is valid |
| `survivors_at_time(numbers, total, time)` | `N*exp(-Z*time)`; all inputs nonnegative |
| `baranov_catch_numbers(numbers, fishing, total, dt)` | `N*(F/Z)*(1-exp(-Z*dt))`; require `0 <= F <= Z` |
| `baranov_catch_biomass(numbers, weight, fishing, total, dt)` | Baranov catch multiplied mathematically by nonnegative weight per fish |
| `mortality_partition(numbers, natural, fishing_rates, dt)` | Named outputs `total_mortality`, `survivors`, `natural_deaths`, `fleet_catch_numbers` |
| `fishing_mortality_at_age(fleet_rates, selectivity)` | Matrix `F[f,a] = fleet_rates[f]*selectivity[f,a]`; number of fleet rates must match rows |

For Z=0, the constraint F<=Z requires F=0 and catch is zero. Zero N, F or duration also gives zero catch after validation. The small-rate limit is `C/(N*F) -> dt` as positive rates tend to zero. Natural deaths use the same competing-risk formula with F replaced by M. Thus the partition satisfies `N = survivors + natural_deaths + sum(fleet_catches)` within floating-point tolerance.

Selectivity values supplied to the F constructor are nonnegative relative values and may exceed one. No normalization is applied. The caller chooses whether a fleet rate is a peak rate or another scale parameter. An empty fleet-rate vector must have a matching zero-row selectivity matrix.

## Age and biomass routines

`advance_numbers_at_age(numbers, total, recruitment, plus_group=true)` returns next-boundary abundance with `S[a]=N[a]*exp(-Z[a])`:

- Start with `[recruitment, S[0], ..., S[A-2]]` using mathematical zero-based labels for this equation only.
- If plus_group is true, add `S[A-1]` to its final entry, including when A=1.
- Reject negative/invalid recruitment, mismatched vectors or a result outside double range.

`population_biomass(numbers, weights)` returns `sum_a N[a]*weight[a]`.

`spawning_biomass(numbers, weights, maturity, total, spawn_time, female_fraction=1)` returns
`sum_a N[a]*exp(-Z[a]*spawn_time)*weight[a]*maturity[a]*female_fraction`.
All age vectors must have equal lengths. spawn_time and female_fraction are in [0,1]; maturity entries are in [0,1]. The mortality vector is not re-estimated by this function. Population biomass is a time-specific weighted sum; **biomass need not balance across ageing** because survivors acquire the next class's weight. Conservation checks across boundaries apply to numbers, accounting for recruitment, removals and terminal outflow.

## Annual step and projection

`annual_population_step(numbers, natural, fishing, weights, maturity, recruitment, spawn_time=0, female_fraction=1, plus_group=true)` returns these fields:

| Field | Shape / meaning |
|---|---|
| `numbers_at_start` | Copy of starting abundance, by age |
| `total_mortality` | Z, by age |
| `survivors` | End-of-year survivors before ageing, by current age |
| `natural_deaths` | Natural deaths during the year, by age |
| `catch_numbers` | Fleet-by-age catch numbers |
| `catch_biomass` | Fleet-by-age catch biomass |
| `total_catch_numbers` | Sum over fleets and ages |
| `total_catch_biomass` | Sum over fleets and ages |
| `biomass_start` | Start-of-year population biomass |
| `spawning_biomass` | Mature biomass at the specified within-year time |
| `terminal_outflow` | Terminal survivors leaving a non-plus age range, otherwise zero |
| `numbers_next` | Next-boundary abundance, by age |
| `recruitment` | Supplied recruitment entering at that next boundary |

`project_population(numbers, natural, fishing, weights, maturity, recruitments, spawn_time=0, female_fraction=1, plus_group=true)` repeats the annual step with **fixed** natural mortality, fishing matrix, weights, maturity, spawning time and female fraction. The nonempty recruitment vector supplies one next-boundary recruitment for each simulated year; all entries are validated before projection. For time-varying inputs, call the annual step explicitly in a loop.

The projection returns `numbers` with Y+1 boundary rows, starting with the initial population, and `years` with Y annual results. Biological chronology is identical in all languages despite native 0/1-based array indexing. Python uses dictionaries, lists and nested row lists; R uses named lists and matrices; Julia uses named tuples, vectors and matrices; C++ uses `MortalityPartition`, `AnnualPopulationResult`, and `PopulationProjection` structs, with vectors/nested vectors. Arrays in results do not alias the supplied inputs; projected history is independent of each annual result's mutable next-abundance vector.

The count identity across each annual boundary is:
`sum(numbers_next) + terminal_outflow = recruitment + sum(survivors)`.
Combining it with competing mortality accounts for every starting fish and supplied recruit. Fleet catches must also reconcile with a single Baranov evaluation using summed fleet F for each age.

## Independent validation and sources

`reference/generate_population_fixtures.py` uses direct Decimal equations, independently of production routines: 750 digits resolve tiny scalar exposure differences, and 100 digits calculate annual scenarios. The suite adds 155 scalar reference cases, 40 scalar rejection cases and eight projection scenarios with 255 field/output comparisons. Cases cover unfished and zero populations, two competing fleets, one-class populations, terminal outflow, plus groups, spawning at the start/end and within a year, zero maturity/female fraction, and extreme representable results.

Native tests check per-age conservation, fleet reconciliation, weighted catches, boundary count balance, shape validation, overflow errors, time-unit scaling and nonmutation. Shared expected-value tolerance is `1e-323 + 1e-12*abs(expected)`; accounting identities additionally permit absolute tolerance 1e-12 for near-zero sums. These are numerical tolerances, not uncertainty in abundance or biology.

[DFO's age-structured whiting model description](https://waves-vagues.dfo-mpo.gc.ca/library-bibliotheque/363925.pdf) presents start-of-year abundance, fleet-specific Baranov catches and a terminal plus group. [FAO's VPA manual](https://www.fao.org/4/x9026e/x9026e06.htm) describes annual cohort survival and catch accounting. [The openMSE technical manual](https://docs.openmse.com/tech-historical.html) also documents competing fleet catches and biomass conversion. The exact annual chronology, output contract and scope restrictions above are CSTAR's explicit modeling choices. Independent scientific review remains pending.

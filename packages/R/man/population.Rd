\name{population}
\alias{population}
\alias{total_mortality}
\alias{survivors_at_time}
\alias{baranov_catch_numbers}
\alias{baranov_catch_biomass}
\alias{mortality_partition}
\alias{fishing_mortality_at_age}
\alias{advance_numbers_at_age}
\alias{population_biomass}
\alias{spawning_biomass}
\alias{annual_population_step}
\alias{project_population}
\title{Competing mortality, catch equations and annual population accounting}
\description{Native deterministic kernels and an annual age-structured projection with explicit spawning, recruitment and terminal-group timing. Scientific specification 0.5.0.}
\usage{
total_mortality(natural, fishing_rates)
survivors_at_time(numbers, total, time)
baranov_catch_numbers(numbers, fishing, total, dt)
baranov_catch_biomass(numbers, weight, fishing, total, dt)
mortality_partition(numbers, natural, fishing_rates, dt)
fishing_mortality_at_age(fleet_rates, selectivity)
advance_numbers_at_age(numbers, total, recruitment, plus_group = TRUE)
population_biomass(numbers, weights)
spawning_biomass(numbers, weights, maturity, total, spawn_time,
                 female_fraction = 1)
annual_population_step(numbers, natural, fishing, weights, maturity,
                       recruitment, spawn_time = 0, female_fraction = 1,
                       plus_group = TRUE)
project_population(numbers, natural, fishing, weights, maturity,
                   recruitments, spawn_time = 0, female_fraction = 1,
                   plus_group = TRUE)
}
\arguments{
\item{numbers}{Nonnegative scalar abundance for scalar kernels and mortality_partition; otherwise a nonempty vector of start-of-year abundance by age. Fractional expected counts are allowed.}
\item{natural}{Nonnegative scalar natural mortality for total_mortality and mortality_partition; otherwise a nonempty age vector.}
\item{fishing_rates, fleet_rates}{Nonnegative fleet-rate vector. An empty vector is allowed.}
\item{total}{Nonnegative total mortality, scalar for scalar kernels or an age vector for age and spawning routines.}
\item{time, dt}{Nonnegative duration matching the reciprocal units of mortality. Annual ageing always advances exactly one year.}
\item{fishing}{Nonnegative scalar fleet mortality for catch kernels, constrained to be no larger than total. For annual_population_step and project_population, a fleet-by-age numeric matrix.}
\item{weight, weights}{Nonnegative scalar weight per fish for scalar catch biomass, or an age vector for biomass and annual routines. Weight units are not converted.}
\item{selectivity}{Nonnegative fleet-by-age relative selectivity matrix; values can exceed one and are not automatically normalized.}
\item{recruitment, recruitments}{Nonnegative recruitment entering the first age class at the next annual boundary, or a nonempty vector supplying one such recruitment for each projected year. No spawning-to-recruitment lag is inferred.}
\item{plus_group}{Scalar logical flag. If TRUE, retain terminal survivors; otherwise report terminal survivors leaving the modeled range as terminal_outflow.}
\item{maturity}{Age vector of fractions in [0,1].}
\item{spawn_time}{Fraction of the year in [0,1] at which spawning biomass is measured. Zero is before mortality; one is after mortality but before ageing.}
\item{female_fraction}{Scalar fraction in [0,1], assumed constant across ages. Use one if numbers already describe females only.}
}
\details{
All numeric inputs must be finite nonnegative real values. Vectors must match the age count; fleet matrices have rows for fleets and columns for ages. Zero-row matrices must retain the age column count. Invalid shapes, domains and result overflow raise errors. No scalar recycling or implicit unit conversion occurs.

Survivors are N*exp(-Z*time). Baranov catch is N*(F/Z)*(1-exp(-Z*dt)); zero Z requires zero F and gives zero catch. Natural deaths use the same equation with M replacing F. Total mortality is M plus all fleet F rates, so fleets compete simultaneously for the same fish.

Annual age classes are one year wide, with mortality, weights and maturity held constant within a year. Start-of-year abundance already includes recruitment that entered at that boundary. At the next boundary survivors age forward and the supplied next recruitment enters the first class. If a plus group is used, survivors from the terminal class are retained; otherwise they are outflow rather than deaths. A one-class plus group combines recruits with all survivors.

Population biomass sums N*weight. Spawning biomass sums N*exp(-Z*spawn_time)*weight*maturity*female_fraction. Catch biomass uses the same supplied age weights. This first model does not separate sexes, areas, seasons, retained catch or discards. It treats fishing mortality as lethal removals. For distinct catch weights, additional explicit routines are required.

The projection keeps biology and fishing fixed across years and uses the supplied recruitments. Time-varying inputs can be implemented by calling annual_population_step explicitly. Arrays are not mutated. Log-domain calculations preserve representable catches/biomass when intermediate probabilities or counts underflow. Final underflow to zero is allowed.

See specs/population.md in the repository for exact chronology, output definitions, numerical conventions and sources. Independent scientific review remains pending.
}
\value{A scalar, age vector, fleet-by-age matrix, or named list. mortality_partition returns total_mortality, survivors, natural_deaths and fleet_catch_numbers. annual_population_step returns numbers_at_start, total_mortality, survivors, natural_deaths, catch_numbers, catch_biomass, total_catch_numbers, total_catch_biomass, biomass_start, spawning_biomass, terminal_outflow, numbers_next and recruitment. project_population returns numbers, a matrix with one initial-boundary row plus one row per simulated year, and years, a list of annual results.}
\examples{
mortality_partition(100, 0.2, c(0.1, 0.2), 1)
baranov_catch_numbers(100, 0, 0, 1)
advance_numbers_at_age(c(100, 50, 25), c(0, 0, 0), 10)
fishing <- matrix(c(0.1, 0.2, 0.3), nrow = 1)
result <- project_population(c(100, 50, 25), rep(0.2, 3), fishing,
                             c(1, 2, 3), c(0, 0.5, 1), c(10, 10),
                             spawn_time = 0.25, female_fraction = 0.5)
result$numbers
}

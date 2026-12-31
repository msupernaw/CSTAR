\name{per_recruit}
\alias{per_recruit}
\alias{equilibrium_numbers_per_recruit}
\alias{spawning_potential_ratio}
\alias{spr_curve}
\alias{solve_spr_target}
\title{Equilibrium per-recruit quantities and bounded SPR targets}
\description{Native equilibrium survivorship, fleet-specific yield, spawning potential ratios and a diagnostic target solver. Scientific specification 0.6.0.}
\usage{
equilibrium_numbers_per_recruit(total, plus_group = TRUE)
per_recruit(natural, fishing, weights, maturity, spawn_time = 0,
            female_fraction = 1, plus_group = TRUE)
spawning_potential_ratio(natural, fishing, weights, maturity,
                         spawn_time = 0, female_fraction = 1, plus_group = TRUE)
spr_curve(natural, selectivity, fleet_shares, fishing_levels, weights,
          maturity, spawn_time = 0, female_fraction = 1, plus_group = TRUE)
solve_spr_target(natural, selectivity, fleet_shares, weights, maturity,
                 target, fishing_lower = 0, fishing_upper = 10,
                 spawn_time = 0, female_fraction = 1, plus_group = TRUE,
                 spr_tolerance = 1e-10, fishing_tolerance = 1e-10,
                 max_iterations = 200)
}
\arguments{
\item{total, natural}{Nonempty finite nonnegative annual mortality vectors by age.}
\item{fishing}{Finite nonnegative fleet-by-age fishing matrix. Zero fleets require a zero-row matrix retaining the age column count.}
\item{weights}{Matched finite nonnegative weights by age, in explicit consistent mass units.}
\item{maturity}{Matched age-specific fractions in [0,1].}
\item{spawn_time}{Fraction of the annual mortality interval before spawning, in [0,1].}
\item{female_fraction}{Scalar fraction in [0,1], held constant across ages.}
\item{plus_group}{Scalar logical flag retaining terminal survivors. A plus group requires positive terminal total mortality and finite equilibrium abundance.}
\item{selectivity}{Finite nonnegative fleet-by-age relative selectivity, with at least one fleet; no normalization is implicit.}
\item{fleet_shares}{Nonnegative fleet proportions summing to one within absolute tolerance 1e-12. They are not automatically rescaled.}
\item{fishing_levels}{Nonempty finite nonnegative fishing-scale grid, whose order and duplicates are retained.}
\item{target}{Desired fractional SPR, strictly above zero and at most one. For example, 0.4 is forty percent, not 40.}
\item{fishing_lower, fishing_upper}{Finite nonnegative search bounds with upper strictly above lower. Bounds are never automatically expanded.}
\item{spr_tolerance}{Positive absolute SPR residual tolerance, less than one.}
\item{fishing_tolerance}{Positive bracket-width tolerance: width <= tolerance*max(1,lower,upper) terminates without convergence unless the SPR residual criterion has been met.}
\item{max_iterations}{Positive integer-valued numeric scalar at most 2147483647.}
}
\details{
Age classes span one year, biological inputs are fixed, and one recruit enters at each annual boundary. Equilibrium numbers start at one and are reduced by survival through preceding ages. A plus group's final entry is divided by 1-exp(-terminal Z), including when there is only one age class. An immortal terminal plus group is undefined and rejected. Without a plus group, terminal survivors are outflow.

Per-recruit catches use the Baranov equation with competing fleet mortalities. Yield multiplies catch by the supplied age weights. Spawning biomass uses the supplied within-year spawning fraction, maturity and female fraction. These assumptions match annual_population_step. Log-domain calculations preserve tiny weighted cohort contributions before final rounding; output overflow raises an error.

SPR is fished spawning biomass per recruit divided by the unfished quantity. The unfished baseline must be finite, positive and representable; zero reproduction or an immortal unfished terminal plus group is rejected. SPR is returned as a fraction.

Curves and targets use F[fleet,age] = level*fleet_shares[fleet]*selectivity[fleet,age]. The level is a fixed-mix fishing scale, not necessarily the total F at any age. Scalar targets are solved by bounded bisection with explicit diagnostics. Convergence requires abs(spr-target) <= spr_tolerance. A narrow bracket or exhausted iteration count alone never means convergence. Status is one of converged, not_bracketed, max_iterations, fishing_tolerance. A failed result returns the best evaluated bracket endpoint by absolute residual, choosing the lower endpoint on a tie.

No stock--recruit feedback, recruitment fitting, MSY or YPR maximization is performed. The caller must choose a target and inspect converged. See specs/per_recruit.md for exact contracts, output definitions and sources. Independent scientific review remains pending.
}
\value{An equilibrium numeric vector; a per-recruit named list containing numbers_per_recruit, total_mortality, survivors_per_recruit, natural_deaths_per_recruit, catch_numbers_per_recruit, yield_per_recruit, fleet_catch_numbers_per_recruit, fleet_yield_per_recruit, total_catch_numbers_per_recruit, total_yield_per_recruit, biomass_per_recruit, spawning_biomass_per_recruit, terminal_outflow_per_recruit; or a scalar fractional SPR. spr_curve returns fishing_levels, spr, spawning_biomass_per_recruit, total_yield_per_recruit and a grid-by-fleet fleet_yield_per_recruit matrix. solve_spr_target returns fishing_level, spr, target, signed residual, iterations, evaluations, lower, upper, spr_lower, spr_upper, converged and status. Evaluations exclude the unfished baseline and include both endpoints.}
\examples{
equilibrium_numbers_per_recruit(rep(log(2), 3))
per_recruit(0.2, matrix(0.3, 1, 1), 2, 1, spawn_time = 0.25)
spr_curve(0.2, matrix(1, 1, 1), 1, c(0, 0.1, 0.5), 2, 1)
answer <- solve_spr_target(0.2, matrix(1, 1, 1), 1, 2, 1, 0.4,
                           spawn_time = 0.25)
stopifnot(answer$converged)
answer$fishing_level
}

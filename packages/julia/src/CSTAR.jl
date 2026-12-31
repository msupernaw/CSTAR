module CSTAR
export von_bertalanffy

"""Length at age; require finite real scalars, linf > 0, k >= 0, age >= t0."""
function von_bertalanffy(linf::Real, k::Real, t0::Real, age::Real)
    values = (linf, k, t0, age)
    if any(x -> x isa Bool, values)
        throw(ArgumentError("Expected finite real scalars"))
    end
    linf, k, t0, age = Float64.(values)
    if !all(isfinite, (linf, k, t0, age)) || linf <= 0 || k < 0 || age < t0
        throw(ArgumentError("Expected finite inputs, linf > 0, k >= 0 and age >= t0"))
    end
    k == 0 && return 0.0
    difference = age - t0
    elapsed = isfinite(difference) ? k*difference : k*age-k*t0
    return linf * -expm1(-elapsed)
end
include("life_history.jl")
export von_bertalanffy_update, von_bertalanffy_age, von_bertalanffy_rate, gompertz_growth, logistic_growth, richards_growth, schnute_growth, length_weight, weight_length, allometric_fecundity, maturity_logistic, maturity_logistic95, maturity_knife_edge, mortality_then_tmax, mortality_then_growth, survival, mortality_from_survival, longevity_from_mortality, normal_length_probability, lognormal_length_probability, age_length_key

include("recruitment.jl")
export constant_recruitment, beverton_holt, beverton_holt_steepness, ricker, ricker_equilibrium, ricker_steepness, beverton_holt_dep, shepherd, deriso

include("selectivity.jl")
export selectivity_logistic, selectivity_logistic95, selectivity_double_logistic, selectivity_normal, selectivity_double_normal, selectivity_tabulated, normalize_selectivity, selectivity_on_grid

include("population.jl")
export total_mortality, survivors_at_time, baranov_catch_numbers, baranov_catch_biomass, mortality_partition, fishing_mortality_at_age, advance_numbers_at_age, population_biomass, spawning_biomass, annual_population_step, project_population

include("per_recruit.jl")
export equilibrium_numbers_per_recruit, per_recruit, spawning_potential_ratio, spr_curve, solve_spr_target

include("catch_inversion.jl")
export catch_at_fishing_level, catch_curve, solve_catch_target

include("observations.jl")
export survey_index, age_composition, normal_nll, lognormal_nll, normal_residual, lognormal_residual, multinomial_nll, multinomial_residuals

include("overdispersion.jl")
export dirichlet_multinomial_nll, dirichlet_multinomial_effective_sample_size, dirichlet_multinomial_residuals

include("ageing_error.jl")
export validate_ageing_error, ageing_error_normal, apply_ageing_error, observed_age_composition, compose_ageing_error

include("estimation.jl")
export positive_transform, inverse_positive_transform, bounded_transform, inverse_bounded_transform, positive_log_jacobian, bounded_log_jacobian, assemble_objective

include("stochastic_recruitment.jl")
export recruitment_deviation_path, recruitment_deviation_diagnostics, recruitment_deviation_nll, apply_recruitment_deviations, stochastic_recruitment

include("fit_diagnostics.jl")
export finite_difference_gradient, check_gradient, parameter_bound_diagnostics, make_fit_result, box_gradient_diagnostics

include("uncertainty.jl")
export finite_difference_hessian, covariance_from_hessian, delta_method_covariance, wald_intervals

include("profiling.jl")
export likelihood_profile, profile_likelihood_interval, refine_profile_interval

include("bootstrap.jl")
export bootstrap_interval

end

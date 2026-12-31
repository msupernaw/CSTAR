# julia --project=packages/julia examples/population.jl
# Ages 1..6 with terminal 6+; lengths cm, weights grams, annual rates.
using CSTAR
ages=1:6
weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[maturity_logistic95(a,3,5) for a in ages]
selectivity=[f == 1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
fishing=fishing_mortality_at_age([.15,.1],selectivity)
initial=[1000,800,600,400,200,100]
recruitments=fill(constant_recruitment(500),5)
result=project_population(initial,fill(.2,6),fishing,weights,maturity,recruitments,.25,.5)
for (y,step) in enumerate(result.years)
    println((year=y-1,biomass_start_g=step.biomass_start,spawning_biomass_g=step.spawning_biomass,
             catch_numbers=step.total_catch_numbers,catch_biomass_g=step.total_catch_biomass))
    accounted=step.survivors+step.natural_deaths+vec(sum(step.catch_numbers;dims=1))
    @assert all(abs.(accounted-step.numbers_at_start) .< 1e-9 .+ 1e-12.*step.numbers_at_start)
    @assert abs(sum(step.numbers_next)+step.terminal_outflow-sum(step.survivors)-recruitments[y]) < 1e-9
end
@assert size(result.numbers) == (6,6) && initial == [1000,800,600,400,200,100]

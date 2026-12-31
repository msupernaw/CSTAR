# julia --project=packages/julia examples/catch_inversion.jl
# Single-year known-rate recovery with supplied abundance; lengths cm, weights g.
using CSTAR
ages=1:6;numbers=[1000,800,600,400,200,100];natural=fill(.2,6)
weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[maturity_logistic95(a,3,5) for a in ages]
selectivity=[f == 1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
shares=[.6,.4];known_level=.35
forward=catch_at_fishing_level(numbers,natural,selectivity,shares,weights,known_level)
answer=solve_catch_target(numbers,natural,selectivity,shares,weights,forward.total_catch_biomass,"biomass",0,2)
println(answer)
@assert answer.converged && abs(answer.fishing_level-known_level) <= 2e-8
recovered=catch_at_fishing_level(numbers,natural,selectivity,shares,weights,answer.fishing_level)
year=annual_population_step(numbers,natural,recovered.fishing_mortality,weights,maturity,500,.25,.5)
@assert abs(year.total_catch_biomass-forward.total_catch_biomass) <= answer.residual_tolerance+1e-8
println(year.numbers_next)
impossible=solve_catch_target([100],[.2],ones(1,1),[1],[2],101)
@assert impossible.status == "target_above_limit" && !impossible.converged

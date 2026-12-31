# julia --project=packages/julia examples/per_recruit.jl
# Illustrative target, fixed fleet shares, ages 1..8 with 8+; weights grams.
using CSTAR
ages=1:8;natural=fill(.2,8)
weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[maturity_logistic95(a,3,5) for a in ages]
selectivity=[f == 1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
shares=[.6,.4]
curve=spr_curve(natural,selectivity,shares,[0,.1,.2,.4,.8],weights,maturity,.25,.5)
for (f,s,y) in zip(curve.fishing_levels,curve.spr,curve.total_yield_per_recruit)
    println((fishing_scale=f,SPR=s,yield_g_per_recruit=y))
end
answer=solve_spr_target(natural,selectivity,shares,weights,maturity,.4,0,5,.25,.5)
println(answer)
@assert answer.converged && abs(answer.residual) <= 1e-10
fishing=fishing_mortality_at_age(answer.fishing_level.*shares,selectivity)
@assert abs(spawning_potential_ratio(natural,fishing,weights,maturity,.25,.5)-.4) <= 1e-10

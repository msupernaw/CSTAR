# julia --project=packages/julia examples/stochastic_recruitment.jl
# Supplied common innovations; recruitment enters at each next annual boundary.
using CSTAR
function run_stochastic_projection()
 z=[parse(Float64,split(line,',')[2]) for line in readlines(joinpath(@__DIR__,"data/observation_draws.csv"))[2:end]]
 baseline=fill(constant_recruitment(500),length(z))
 ar=stochastic_recruitment(baseline,z,.3,.6);independent=stochastic_recruitment(baseline,z,.3)
 d=recruitment_deviation_diagnostics(ar.path.deviations,.3,.6)
 @assert all(abs.(z.-d.path.standardized_innovations).<1e-12)
 objective=assemble_objective(["recruitment_process"],[d.total_nll]);@assert isfinite(objective.total)
 ages=1:6;initial=[1000,800,600,400,200,100]
 weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
 maturity=[maturity_logistic95(a,3,5) for a in ages]
 selection=[f==1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
 fishing=fishing_mortality_at_age([.15,.1],selection)
 projection=project_population(initial,fill(.2,6),fishing,weights,maturity,ar.recruitment,.25,.5)
 for (i,step) in enumerate(projection.years)
  @assert all(abs.(step.survivors+step.natural_deaths+vec(sum(step.catch_numbers;dims=1))-step.numbers_at_start).<1e-9 .+1e-12.*step.numbers_at_start)
  @assert abs(sum(step.numbers_next)+step.terminal_outflow-sum(step.survivors)-ar.recruitment[i])<1e-9 && abs(step.numbers_next[1]-ar.recruitment[i])<1e-9
 end
 return (ar=ar,independent=independent,diagnostics=d,objective=objective,projection=projection)
end
function print_stochastic_projection(result)
 println("boundary_year,independent_recruits,ar1_recruits,ar1_log_variance,process_nll")
 for i in eachindex(result.ar.recruitment)
  println(join([i,result.independent.recruitment[i],result.ar.recruitment[i],result.ar.path.marginal_variances[i],result.diagnostics.nll_by_year[i]],','))
 end
 println(result.objective)
end
print_stochastic_projection(run_stochastic_projection())

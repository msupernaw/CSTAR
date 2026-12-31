# julia --project=packages/julia examples/ageing_error.jl
# Ageing error and observed-bin aggregation; lengths cm, biomass grams, annual rates.
using CSTAR
function main()
 ages=1:6;numbers=[1000,800,600,400,200,100];natural=fill(.2,6)
 weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
 maturity=[maturity_logistic95(a,3,5) for a in ages]
 selectivity=[f==1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
 fishing=fishing_mortality_at_age([.15,.1],selectivity)
 error=ageing_error_normal([a-0.15 for a in ages],[0.35+0.07*a for a in ages],[-Inf,1.5,2.5,3.5,4.5,5.5,Inf])
 aggregation=[1 0 0 0;0 1 0 0;0 0 1 0;0 0 0 1;0 0 0 1;0 0 0 1]
 combined=compose_ageing_error(error,aggregation)
 println("year,predicted_4plus,observed_4plus,multinomial_nll,dm_nll_observed_scale")
 for line in readlines(joinpath(@__DIR__,"data/observation_draws.csv"))[2:end]
  row=split(line,',');step=annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
  survey=survey_index(numbers,step.total_mortality,selectivity[1,:],weights,.5,.01,"biomass")
  vulnerable=survey.vulnerable_numbers_at_age;p=observed_age_composition(vulnerable,combined)
  mapped=apply_ageing_error(vulnerable,combined);sequential=apply_ageing_error(apply_ageing_error(vulnerable,error),aggregation)
  @assert abs(sum(mapped)-sum(vulnerable))<1e-8 && all(abs.(mapped.-sequential).<1e-9)
  counts=zeros(4);cdf=cumsum(p);cdf[end]=1
  for u in parse.(Float64,split(row[4],'|'))
   a=findfirst(x->u<x,cdf);counts[a]+=1
  end
  score=multinomial_nll(counts,p)
  # Alternative DM on observed bins, not the push-forward of a latent DM.
  dm=dirichlet_multinomial_nll(counts,p,10)
  @assert sum(counts)==200 && isfinite(score) && isfinite(dm)
  println(join([row[1],p[end],counts[end]/200,score,dm],','));numbers=step.numbers_next
 end
end
main()

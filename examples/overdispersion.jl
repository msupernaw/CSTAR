# julia --project=packages/julia examples/overdispersion.jl
# Polya urn overdispersed compositions; lengths cm, biomass grams, annual rates.
using CSTAR
function main()
 ages=1:6;numbers=[1000,800,600,400,200,100];natural=fill(.2,6)
 weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
 maturity=[maturity_logistic95(a,3,5) for a in ages]
 selectivity=[f==1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
 fishing=fishing_mortality_at_age([.15,.1],selectivity)
 theta=10.0
 println("year,dm_nll,multinomial_nll,effective_sample_size,variance_inflation")
 for line in readlines(joinpath(@__DIR__,"data/observation_draws.csv"))[2:end]
  row=split(line,',');step=annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
  survey=survey_index(numbers,step.total_mortality,selectivity[1,:],weights,.5,.01,"biomass")
  p=age_composition(survey.vulnerable_numbers_at_age);counts=zeros(6)
  # Polya urn reinforcement gives a DM(theta*p) composition.
  for (j,u) in enumerate(parse.(Float64,split(row[4],'|')))
   cdf=cumsum((theta.*p.+counts)./(theta+j-1));cdf[end]=1
   a=findfirst(x->u<x,cdf);counts[a]+=1
  end
  nll=dirichlet_multinomial_nll(counts,p,theta);d=dirichlet_multinomial_residuals(counts,p,theta)
  @assert sum(counts)==200 && isfinite(nll) && abs(d.effective_sample_size-200*11/210)<1e-12 && all(isfinite,d.standardized_residuals)
  println(join([row[1],nll,multinomial_nll(counts,p),d.effective_sample_size,d.variance_inflation],','));numbers=step.numbers_next
 end
end
main()

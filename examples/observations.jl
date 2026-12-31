# julia --project=packages/julia examples/observations.jl
# Shared synthetic observations; lengths cm, biomass grams, annual rates.
using CSTAR
function main()
 ages=1:6;numbers=[1000,800,600,400,200,100];natural=fill(.2,6)
 weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
 maturity=[maturity_logistic95(a,3,5) for a in ages]
 selectivity=[f==1 ? selectivity_logistic95(a,2,4) : selectivity_double_normal(a,4,1.5,2) for f in 1:2,a in ages]
 fishing=fishing_mortality_at_age([.15,.1],selectivity)
 println("year,predicted_index,observed_lognormal,normal_nll,lognormal_nll,multinomial_nll")
 for line in readlines(joinpath(@__DIR__,"data/observation_draws.csv"))[2:end]
  row=split(line,',');step=annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
  survey=survey_index(numbers,step.total_mortality,selectivity[1,:],weights,.5,.01,"biomass")
  pred=survey.expected_index;p=age_composition(survey.vulnerable_numbers_at_age)
  zn,zl=parse(Float64,row[2]),parse(Float64,row[3]);on=pred+.1*pred*zn;ol=pred*exp(-.2^2/2+.2*zl)
  counts=zeros(6);cdf=cumsum(p);cdf[end]=1
  for u in parse.(Float64,split(row[4],'|'))
   a=findfirst(x->u<x,cdf);counts[a]+=1
  end
  scores=[normal_nll(on,pred,.1*pred),lognormal_nll(ol,pred,.2),multinomial_nll(counts,p)]
  @assert sum(counts)==200 && all(isfinite,scores)
  @assert abs(normal_residual(on,pred,.1*pred)-zn)<1e-12 && abs(lognormal_residual(ol,pred,.2)-zl)<1e-12
  @assert multinomial_residuals(counts,p).sample_size==200
  println(join([row[1],pred,ol,scores...],','));numbers=step.numbers_next
 end
end
main()

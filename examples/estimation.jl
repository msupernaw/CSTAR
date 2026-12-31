# julia --project=packages/julia examples/estimation.jl
# Noiseless recovery, not a general optimizer API or uncertainty analysis.
using CSTAR
function estimation_golden(f,lo,hi)
 ratio=(sqrt(5)-1)/2;c=hi-ratio*(hi-lo);d=lo+ratio*(hi-lo);fc,fd=f(c),f(d)
 for _ in 1:64
  if fc<fd
   hi,d,fd=d,c,fc;c=hi-ratio*(hi-lo);fc=f(c)
  else
   lo,c,fc=c,d,fd;d=lo+ratio*(hi-lo);fd=f(d)
  end
 end
 return (lo+hi)/2
end
function run_estimation_example()
 data=parse.(Float64,split(readlines(joinpath(@__DIR__,"../tests/fixtures/estimation_recovery.csv"))[2],','))
 qtrue,mtrue,observed,sd=data[1:4];counts=data[5:6];evaluations=0
 function objective(uq,um)
  evaluations+=1;candidate_q=positive_transform(uq);candidate_midpoint=bounded_transform(um,.5,5.5)
  selection=[selectivity_logistic(a,candidate_midpoint,log(3)) for a in (2,4)]
  survey=survey_index([100,100],[.2,.2],selection,[1,1],.5,candidate_q)
  p=observed_age_composition(survey.vulnerable_numbers_at_age,[.9 .1;.1 .9])
  # MLE reparameterization: no parameter-transform Jacobian is added.
  return assemble_objective(["survey_index","age_composition"],[normal_nll(observed,survey.expected_index,sd),multinomial_nll(counts,p)])
 end
 fit_q(um)=estimation_golden(uq->objective(uq,um).total,log(.001),log(.2))
 um=estimation_golden(u->objective(fit_q(u),u).total,-4,4);uq=fit_q(um)
 q,midpoint=positive_transform(uq),bounded_transform(um,.5,5.5);answer=objective(uq,um)
 known=objective(inverse_positive_transform(qtrue),inverse_bounded_transform(mtrue,.5,5.5))
 @assert objective(uq+.1,um).total>answer.total && objective(uq,um+.1).total>answer.total
 @assert abs(q-qtrue)<1e-7 && abs(midpoint-mtrue)<1e-5 && abs(answer.total-known.total)<1e-9
 return (catchability=q,midpoint=midpoint,evaluations=evaluations,objective=answer)
end
println(run_estimation_example())

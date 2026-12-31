# Gaussian log-recruitment deviations; specs/stochastic_recruitment.md.
function _sr_vector(values)
 _obs_check(values isa AbstractVector && !isempty(values));return [_obs_finite(x)[1] for x in values]
end
function _sr_parameters(sigma,rho,initialization,initial)
 sigma,rho,initial=_obs_finite(sigma,rho,initial);_obs_check(sigma>=0&&abs(rho)<1)
 _obs_check(initialization isa AbstractString && initialization in ("stationary","conditional"));_obs_check(initialization!="stationary"||initial==0)
 first_sd=initialization=="stationary" ? sigma/sqrt((1-rho)*(1+rho)) : sigma
 _obs_check(isfinite(first_sd)&&isfinite(first_sd*first_sd)&&isfinite(sigma*sigma))
 return sigma,rho,initialization,initial,first_sd
end
function _sr_build(values,sigma,rho,initialization,initial,generated)
 values=_sr_vector(values);sigma,rho,initialization,initial,first_sd=_sr_parameters(sigma,rho,initialization,initial)
 deviations=Float64[];conditional=Float64[];sds=Float64[];means=Float64[];variances=Float64[];innovations=Float64[]
 previous=initial;mu=initial;variance=0.0
 for (i,x) in enumerate(values)
  cm=i==1&&initialization=="stationary" ? 0.0 : rho*previous;sd=i==1 ? first_sd : sigma
  mu=initialization=="stationary" ? 0.0 : rho*mu
  variance=initialization=="stationary" ? first_sd*first_sd : (rho*rho)*variance+sigma*sigma
  _obs_check(isfinite(variance));value=generated ? _obs_finite(cm+sd*x)[1] : x
  z=generated ? x : normal_residual(value,cm,sd)
  push!(deviations,value);push!(conditional,cm);push!(sds,sd);push!(means,mu);push!(variances,variance);push!(innovations,z);previous=value
 end
 return (sigma=sigma,rho=rho,initialization=initialization,initial=initial,deviations=deviations,conditional_means=conditional,innovation_sds=sds,marginal_means=means,marginal_variances=variances,standardized_innovations=innovations)
end
"""Generate Gaussian log deviations from supplied standard normal innovations; sigma is innovation SD."""
recruitment_deviation_path(innovations,sigma,rho=0,initialization="stationary",initial=0)=_sr_build(innovations,sigma,rho,initialization,initial,true)
function recruitment_deviation_diagnostics(deviations,sigma,rho=0,initialization="stationary",initial=0)
 sigma,=_obs_finite(sigma);_obs_check(sigma>0);path=_sr_build(deviations,sigma,rho,initialization,initial,false)
 terms=[normal_nll(e,m,s) for (e,m,s) in zip(path.deviations,path.conditional_means,path.innovation_sds)]
 return (path=path,nll_by_year=terms,total_nll=assemble_objective(["deviation_$i" for i in eachindex(terms)],terms).total)
end
recruitment_deviation_nll(deviations,sigma,rho=0,initialization="stationary",initial=0)=recruitment_deviation_diagnostics(deviations,sigma,rho,initialization,initial).total_nll
function apply_recruitment_deviations(baseline,deviations,marginal_means,marginal_variances,parameterization="mean")
 baseline=_pop_vector(baseline);deviations=_sr_vector(deviations);means=_sr_vector(marginal_means);variances=_pop_vector(marginal_variances)
 _obs_check(length(baseline)==length(deviations)==length(means)==length(variances))
 _obs_check(parameterization isa AbstractString && parameterization in ("mean","median"));result=Float64[]
 for (b,e,m,v) in zip(baseline,deviations,means,variances)
  if b==0 || (e==m && (parameterization=="median"||v==0))
   push!(result,b);continue
  end
  terms=[log(b),e,-m,parameterization=="mean" ? -v/2 : 0.0];scale=maximum(abs,terms)
  logvalue=scale==0 ? 0.0 : scale*_obs_sum(x/scale for x in terms);_obs_check(!isnan(logvalue));push!(result,_pop_exp(logvalue))
 end
 return result
end
function stochastic_recruitment(baseline,innovations,sigma,rho=0,initialization="stationary",initial=0,parameterization="mean")
 baseline=_pop_vector(baseline);path=recruitment_deviation_path(innovations,sigma,rho,initialization,initial)
 values=apply_recruitment_deviations(baseline,path.deviations,path.marginal_means,path.marginal_variances,parameterization)
 return (baseline=baseline,parameterization=parameterization,path=path,recruitment=values)
end

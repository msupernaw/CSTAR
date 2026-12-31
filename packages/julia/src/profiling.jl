# Evaluated profiles and grid-based intervals; specs/profiling.md.
function likelihood_profile(grid,nll,accepted,reference_parameter,reference_nll,nll_tolerance=1e-8)
 grid=_fit_vector(grid)
 _obs_check(nll isa AbstractVector&&accepted isa AbstractVector&&length(grid)==length(nll)==length(accepted)&&length(grid)<=2147483647&&all(diff(grid).>0))
 _obs_check(all(v->v isa Real&&!(v isa Bool),nll)&&all(v->v isa Bool,accepted));converted=Float64.(nll)
 _obs_check(all(!isnan(v)&&v!=-Inf&&(!isinf(v)||isinf(original)) for (v,original) in zip(converted,nll)))
 nll=converted;accepted=collect(accepted);ref,base,tol=_obs_finite(reference_parameter,reference_nll,nll_tolerance);_obs_check(tol>=0&&ref in grid)
 valid=accepted.&isfinite.(nll);delta=fill(Inf,length(grid));better=false
 for i in eachindex(grid)
  if valid[i];d=_obs_finite(nll[i]-base)[1];better=better||d< -tol;delta[i]=max(0.0,d);end
 end
 anchor=findfirst(==(ref),grid);anchor_ok=valid[anchor]&&abs(nll[anchor]-base)<=tol;anchor_ok&&(delta[anchor]=0)
 status=!anchor_ok ? "invalid_anchor" : better ? "better_minimum" : "ok"
 return (grid=grid,nll=nll,accepted=accepted,valid=valid,delta_nll=delta,reference_parameter=ref,reference_nll=base,nll_tolerance=tol,status=status,usable=status=="ok",failed_points=length(grid)-sum(valid),accepted_points=sum(valid))
end
function profile_likelihood_interval(profile,cutoff=1.920729410347062)
 _obs_check(all(hasproperty(profile,k) for k in (:grid,:nll,:accepted,:reference_parameter,:reference_nll,:nll_tolerance)))
 p=likelihood_profile(profile.grid,profile.nll,profile.accepted,profile.reference_parameter,profile.reference_nll,profile.nll_tolerance)
 cutoff,=_obs_finite(cutoff);_obs_check(cutoff>0)
 result=(profile=p,cutoff=cutoff,lower=nothing,upper=nothing,lower_status="invalid_profile",upper_status="invalid_profile",lower_bracket=nothing,upper_bracket=nothing,complete=false,status=p.status,sampled_components=0)
 !p.usable&&return result
 inside=p.valid.&(p.delta_nll.<=cutoff);components=sum(v&&(i==1||!inside[i-1]) for (i,v) in enumerate(inside));anchor=findfirst(==(p.reference_parameter),p.grid)
 function crossing(direction)
  inner=anchor;outer=inner+direction
  while 1<=outer<=length(p.grid)
   !p.valid[outer]&&return nothing,"failed_refit",nothing
   if p.delta_nll[outer]>cutoff
    a,b=p.grid[inner],p.grid[outer];di,do_=p.delta_nll[inner],p.delta_nll[outer];fraction=(cutoff-di)/(do_-di)
    value=di==cutoff ? a : _obs_finite(a*(1-fraction)+b*fraction)[1]
    return value,di==cutoff ? "grid_point" : "interpolated",sort([a,b])
   end
   inner=outer;outer+=direction
  end
  return nothing,"grid_limit",nothing
 end
 lower,ls,lb=crossing(-1);upper,us,ub=crossing(1);complete=lower!==nothing&&upper!==nothing
 return (;result...,lower=lower,upper=upper,lower_status=ls,upper_status=us,lower_bracket=lb,upper_bracket=ub,complete=complete,status=complete ? "complete" : "incomplete",sampled_components=components)
end
function refine_profile_interval(profile,refit,cutoff=1.920729410347062,parameter_tolerance=1e-6,max_evaluations=100)
 initial=profile_likelihood_interval(profile,cutoff);p=initial.profile
 tolerance,budget=_obs_finite(parameter_tolerance,max_evaluations)
 _obs_check(applicable(refit,p.reference_parameter)&&tolerance>0&&budget==floor(budget)&&0<=budget<=2147483647-length(p.grid))
 evaluations=0;side_counts=[0,0];endpoints=Union{Nothing,Float64}[nothing,nothing]
 statuses=[initial.lower_status,initial.upper_status];brackets=Any[initial.lower_bracket,initial.upper_bracket]
 function result(status,components)
  return (profile=p,cutoff=initial.cutoff,parameter_tolerance=tolerance,max_evaluations=Int(budget),evaluations=evaluations,
          lower_evaluations=side_counts[1],upper_evaluations=side_counts[2],lower=endpoints[1],upper=endpoints[2],
          lower_status=statuses[1],upper_status=statuses[2],lower_bracket=brackets[1],upper_bracket=brackets[2],
          complete=all(x->x!==nothing,endpoints),status=status,sampled_components=components)
 end
 !p.usable&&return result(p.status,initial.sampled_components)
 for side in 1:2
  bracket=brackets[side];bracket===nothing&&continue
  outer,inner=side==1 ? bracket : reverse(bracket)
  while true
   lo,hi=minmax(inner,outer);brackets[side]=[lo,hi]
   width=hi-lo;mid=isfinite(width) ? lo+width/2 : lo/2+hi/2
   if width<=tolerance;endpoints[side]=mid;statuses[side]="converged";break;end
   if evaluations>=budget;statuses[side]="evaluation_limit";break;end
   if !(lo<mid<hi);statuses[side]="precision_limit";break;end
   sample=refit(mid);_obs_check(hasproperty(sample,:nll)&&hasproperty(sample,:accepted))
   _obs_check(sample.nll isa Real&&!(sample.nll isa Bool)&&sample.accepted isa Bool)
   at=searchsortedfirst(p.grid,mid);grid=copy(p.grid);cost=copy(p.nll);accepted=copy(p.accepted)
   # Validate before insertion into Float64 arrays can convert malformed nonfinite values.
   value=Float64(sample.nll);_obs_check(!isnan(value)&&value!=-Inf&&(!isinf(value)||isinf(sample.nll)))
   insert!(grid,at,mid);insert!(cost,at,value);insert!(accepted,at,sample.accepted)
   p=likelihood_profile(grid,cost,accepted,p.reference_parameter,p.reference_nll,p.nll_tolerance)
   evaluations+=1;side_counts[side]+=1
   if !p.usable
    endpoints.=nothing;statuses.=p.status;return result(p.status,0)
   end
   if !p.valid[at];statuses[side]="failed_refit";break;end
   if p.delta_nll[at]<=cutoff;inner=mid;else;outer=mid;end
  end
 end
 return result(all(x->x!==nothing,endpoints) ? "complete" : "incomplete",profile_likelihood_interval(p,cutoff).sampled_components)
end

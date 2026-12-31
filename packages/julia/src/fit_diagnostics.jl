# Optimizer-independent diagnostics; specs/fit_diagnostics.md.
function _fit_vector(x)
 _obs_check(x isa AbstractVector && !isempty(x));return [_obs_finite(v)[1] for v in x]
end
function finite_difference_gradient(objective,parameters,relative_step=1e-5)
 x=_fit_vector(parameters);step,=_obs_finite(relative_step);_obs_check(0<step<=.1&&length(x)<=(2147483647-1)/2)
 _obs_check(applicable(objective,x));f0,=_obs_finite(objective(copy(x)));gradient=Float64[];forward=Float64[];backward=Float64[]
 for i in eachindex(x)
  h=step*max(1,abs(x[i]));xp=x[i]+h;xm=x[i]-h;_obs_check(isfinite(xp)&&isfinite(xm)&&xm<x[i]<xp)
  hf=xp-x[i];hb=x[i]-xm;plus=copy(x);minus=copy(x);plus[i]=xp;minus[i]=xm
  fp,=_obs_finite(objective(plus));fm,=_obs_finite(objective(minus))
  sf,sb=_obs_finite(normal_residual(fp,f0,hf),normal_residual(f0,fm,hb));d,=_obs_finite((hb/(hf+hb))*sf+(hf/(hf+hb))*sb)
  push!(gradient,d);push!(forward,hf);push!(backward,hb)
 end
 return (parameters=x,objective=f0,gradient=gradient,forward_steps=forward,backward_steps=backward,evaluations=2*length(x)+1,relative_step=step)
end
function check_gradient(analytic,numerical,absolute_tolerance=1e-5,relative_tolerance=1e-4)
 a=_fit_vector(analytic);n=_fit_vector(numerical);atol,rtol=_obs_finite(absolute_tolerance,relative_tolerance)
 _obs_check(length(a)==length(n)&&atol>=0&&0<=rtol<1&&(atol>0||rtol>0))
 errors=abs.(a.-n);tolerances=atol.+rtol.*max.(abs.(a),abs.(n));_obs_check(all(isfinite,tolerances))
 scaled=[t>0 ? abs(normal_residual(x,y,t)) : e==0 ? 0.0 : Inf for (x,y,e,t) in zip(a,n,errors,tolerances)]
 return (analytic=a,numerical=n,absolute_errors=errors,tolerances=tolerances,scaled_errors=scaled,absolute_tolerance=atol,relative_tolerance=rtol,passed=all(errors.<=tolerances))
end
function parameter_bound_diagnostics(parameters,lower,upper,tolerance=1e-6)
 x=_fit_vector(parameters);_obs_check(lower isa AbstractVector && upper isa AbstractVector && length(x)==length(lower)==length(upper))
 _obs_check(all(v->v isa Real&&!(v isa Bool),lower)&&all(v->v isa Real&&!(v isa Bool),upper));lower=Float64.(lower);upper=Float64.(upper)
 _obs_check(all(!isnan(l)&&!isnan(u)&&l!=Inf&&u!=-Inf&&l<=v<=u for (v,l,u) in zip(x,lower,upper)))
 t,=_obs_finite(tolerance);_obs_check(0<=t<1);dl=x.-lower;du=upper.-x
 nl=[isfinite(l)&&d<=t*max(1,abs(v),abs(l)) for (v,l,d) in zip(x,lower,dl)]
 nu=[isfinite(u)&&d<=t*max(1,abs(v),abs(u)) for (v,u,d) in zip(x,upper,du)]
 return (parameters=x,lower=lower,upper=upper,lower_distances=dl,upper_distances=du,near_lower=nl,near_upper=nu,fixed=lower.==upper,tolerance=t,any_near_boundary=any(nl)||any(nu))
end
function _fit_count(x)
 v,=_obs_finite(x);_obs_check(-1<=v<=2147483647&&v==floor(v));return Int(v)
end
function make_fit_result(parameter_names,parameters,optimizer_parameters,objective,reported_objective,gradient,
                         optimizer,backend_status,message,iterations,evaluations,gradient_tolerance=1e-5,objective_tolerance=1e-8)
 names=parameter_names;_obs_check(names isa AbstractVector && !isempty(names)&&all(n->n isa AbstractString&&!isempty(n),names)&&length(unique(names))==length(names))
 p=_fit_vector(parameters);u=_fit_vector(optimizer_parameters);_obs_check(length(names)==length(p)==length(u))
 _obs_check(optimizer isa AbstractString&&!isempty(optimizer)&&message isa AbstractString)
 _obs_check(backend_status isa AbstractString&&backend_status in ("converged","iteration_limit","evaluation_limit","failed","unknown"))
 _obs_check(all(hasproperty(objective,k) for k in (:names,:contributions,:weights)))
 canonical=assemble_objective(objective.names,objective.contributions,objective.weights)
 _obs_check(reported_objective isa Real&&!(reported_objective isa Bool));reported=Float64(reported_objective)
 _obs_check(!isnan(reported)&&reported!=-Inf&&(!isinf(reported)||isinf(reported_objective)))
 g=gradient===nothing ? nothing : _fit_vector(gradient);_obs_check(g===nothing||length(g)==length(p))
 gtol,otol=_obs_finite(gradient_tolerance,objective_tolerance);_obs_check(gtol>=0&&0<=otol<1)
 total=canonical.total;available=g!==nothing;norm=available ? maximum(abs,g) : nothing
 consistent=isfinite(total)&&isfinite(reported)&&abs(total-reported)<=otol*max(1,abs(total),abs(reported))
 small=available&&norm<=gtol;passed=consistent&&small
 return (parameter_names=String.(names),parameters=p,optimizer_parameters=u,objective=canonical,reported_objective=reported,gradient=g,gradient_inf_norm=norm,optimizer=String(optimizer),backend_status=String(backend_status),message=String(message),
         iterations=_fit_count(iterations),evaluations=_fit_count(evaluations),gradient_tolerance=gtol,objective_tolerance=otol,objective_consistent=consistent,gradient_available=available,gradient_small=small,diagnostics_passed=passed,converged=backend_status=="converged"&&passed)
end

function box_gradient_diagnostics(parameters,gradient,lower,upper,gradient_tolerance=1e-5)
 b=parameter_bound_diagnostics(parameters,lower,upper,0);x=b.parameters;g=_fit_vector(gradient)
 tol,=_obs_finite(gradient_tolerance);_obs_check(length(x)==length(g)&&tol>=0)
 al=x.==b.lower;au=x.==b.upper
 residual=[f ? 0.0 : l ? min(v,0.0) : u ? max(v,0.0) : v for (v,l,u,f) in zip(g,al,au,b.fixed)]
 norm=maximum(abs,residual)
 return (parameters=x,gradient=g,lower=b.lower,upper=b.upper,active_lower=al,active_upper=au,fixed=b.fixed,
         kkt_gradient=residual,gradient_inf_norm=maximum(abs,g),kkt_inf_norm=norm,gradient_tolerance=tol,stationary=norm<=tol)
end

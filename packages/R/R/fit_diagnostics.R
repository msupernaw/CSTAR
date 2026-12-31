# Optimizer-independent diagnostics; specs/fit_diagnostics.md.
.fit_vector <- function(x) {.obs_check(is.numeric(x)&&!is.complex(x)&&is.null(dim(x))&&length(x)>0&&all(is.finite(x)));as.double(x)}
finite_difference_gradient <- function(objective,parameters,relative_step=1e-5) {
 .obs_check(is.function(objective));x<-.fit_vector(parameters);step<-.obs_finite(relative_step)[1];.obs_check(step>0&&step<=.1&&length(x)<=(2147483647-1)/2)
 f0<-.obs_finite(objective(x))[1];gradient<-forward<-backward<-numeric(length(x))
 for(i in seq_along(x)) {
  h<-step*max(1,abs(x[i]));xp<-x[i]+h;xm<-x[i]-h;.obs_check(is.finite(xp)&&is.finite(xm)&&xm<x[i]&&x[i]<xp)
  hf<-xp-x[i];hb<-x[i]-xm;plus<-minus<-x;plus[i]<-xp;minus[i]<-xm
  fp<-.obs_finite(objective(plus))[1];fm<-.obs_finite(objective(minus))[1]
  slopes<-.obs_finite(normal_residual(fp,f0,hf),normal_residual(f0,fm,hb))
  gradient[i]<-.obs_finite((hb/(hf+hb))*slopes[1]+(hf/(hf+hb))*slopes[2])[1];forward[i]<-hf;backward[i]<-hb
 }
 list(parameters=x,objective=f0,gradient=gradient,forward_steps=forward,backward_steps=backward,evaluations=2*length(x)+1,relative_step=step)
}
check_gradient <- function(analytic,numerical,absolute_tolerance=1e-5,relative_tolerance=1e-4) {
 a<-.fit_vector(analytic);n<-.fit_vector(numerical);v<-.obs_finite(absolute_tolerance,relative_tolerance);atol<-v[1];rtol<-v[2]
 .obs_check(length(a)==length(n)&&atol>=0&&rtol>=0&&rtol<1&&(atol>0||rtol>0))
 errors<-abs(a-n);tolerances<-atol+rtol*pmax(abs(a),abs(n));.obs_check(all(is.finite(tolerances)))
 scaled<-vapply(seq_along(a),function(i) if(tolerances[i]>0) abs(normal_residual(a[i],n[i],tolerances[i])) else if(errors[i]==0) 0 else Inf,numeric(1))
 list(analytic=a,numerical=n,absolute_errors=errors,tolerances=tolerances,scaled_errors=scaled,absolute_tolerance=atol,relative_tolerance=rtol,passed=all(errors<=tolerances))
}
parameter_bound_diagnostics <- function(parameters,lower,upper,tolerance=1e-6) {
 x<-.fit_vector(parameters)
 .obs_check(is.numeric(lower)&&!is.complex(lower)&&is.null(dim(lower))&&is.numeric(upper)&&!is.complex(upper)&&is.null(dim(upper))&&length(x)==length(lower)&&length(x)==length(upper)&&!anyNA(lower)&&!anyNA(upper)&&all(lower!=Inf)&&all(upper!=-Inf)&&all(lower<=x & x<=upper))
 lower<-as.double(lower);upper<-as.double(upper);t<-.obs_finite(tolerance)[1];.obs_check(t>=0&&t<1)
 dl<-x-lower;du<-upper-x;nl<-is.finite(lower)&dl<=t*pmax(1,abs(x),abs(lower));nu<-is.finite(upper)&du<=t*pmax(1,abs(x),abs(upper))
 list(parameters=x,lower=lower,upper=upper,lower_distances=dl,upper_distances=du,near_lower=nl,near_upper=nu,fixed=lower==upper,tolerance=t,any_near_boundary=any(nl|nu))
}
.fit_count <- function(x) {v<-.obs_finite(x)[1];.obs_check(v>=-1&&v<=2147483647&&v==floor(v));v}
make_fit_result <- function(parameter_names,parameters,optimizer_parameters,objective,reported_objective,gradient,
                            optimizer,backend_status,message,iterations,evaluations,gradient_tolerance=1e-5,objective_tolerance=1e-8) {
 names<-parameter_names;.obs_check(is.character(names)&&is.null(dim(names))&&length(names)>0&&!anyNA(names)&&all(nchar(names)>0)&&!anyDuplicated(names))
 p<-.fit_vector(parameters);u<-.fit_vector(optimizer_parameters);.obs_check(length(names)==length(p)&&length(p)==length(u))
 .obs_check(is.character(optimizer)&&length(optimizer)==1L&&!is.na(optimizer)&&nchar(optimizer)>0&&is.character(message)&&length(message)==1L&&!is.na(message))
 .obs_check(is.character(backend_status)&&length(backend_status)==1L&&!is.na(backend_status)&&backend_status %in% c("converged","iteration_limit","evaluation_limit","failed","unknown"))
 .obs_check(is.list(objective)&&all(c("names","contributions","weights") %in% names(objective)))
 canonical<-assemble_objective(objective$names,objective$contributions,objective$weights)
 .obs_check(is.numeric(reported_objective)&&!is.complex(reported_objective)&&length(reported_objective)==1L&&!is.na(reported_objective)&&reported_objective!=-Inf)
 reported<-as.double(reported_objective);g<-if(is.null(gradient)) NULL else .fit_vector(gradient);.obs_check(is.null(g)||length(g)==length(p))
 v<-.obs_finite(gradient_tolerance,objective_tolerance);gtol<-v[1];otol<-v[2];.obs_check(gtol>=0&&otol>=0&&otol<1)
 total<-canonical$total;available<-!is.null(g);norm<-if(available) max(abs(g)) else NULL
 consistent<-is.finite(total)&&is.finite(reported)&&abs(total-reported)<=otol*max(1,abs(total),abs(reported))
 small<-available&&norm<=gtol;passed<-consistent&&small
 list(parameter_names=as.character(names),parameters=p,optimizer_parameters=u,objective=canonical,reported_objective=reported,gradient=g,gradient_inf_norm=norm,optimizer=optimizer,backend_status=backend_status,message=message,
      iterations=.fit_count(iterations),evaluations=.fit_count(evaluations),gradient_tolerance=gtol,objective_tolerance=otol,objective_consistent=consistent,gradient_available=available,gradient_small=small,diagnostics_passed=passed,converged=backend_status=="converged"&&passed)
}

box_gradient_diagnostics <- function(parameters,gradient,lower,upper,gradient_tolerance=1e-5) {
 b<-parameter_bound_diagnostics(parameters,lower,upper,0);x<-b$parameters;g<-.fit_vector(gradient)
 tol<-.obs_finite(gradient_tolerance)[1];.obs_check(length(x)==length(g)&&tol>=0)
 al<-x==b$lower;au<-x==b$upper
 residual<-ifelse(b$fixed,0,ifelse(al,pmin(g,0),ifelse(au,pmax(g,0),g)))
 norm<-max(abs(residual))
 list(parameters=x,gradient=g,lower=b$lower,upper=b$upper,active_lower=al,active_upper=au,fixed=b$fixed,
      kkt_gradient=residual,gradient_inf_norm=max(abs(g)),kkt_inf_norm=norm,gradient_tolerance=tol,stationary=norm<=tol)
}

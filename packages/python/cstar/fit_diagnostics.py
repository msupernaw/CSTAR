"""Optimizer-independent diagnostics and fit reports; specs/fit_diagnostics.md."""
import math
from .observations import _check,_finite,normal_residual
from .estimation import assemble_objective


def _vector(values):
    try:values=list(values)
    except TypeError as error:raise ValueError('Expected a finite parameter vector') from error
    _check(len(values)>0)
    return [_finite(x)[0] for x in values]


def _names(names):
    _check(not isinstance(names,str))
    try:names=list(names)
    except TypeError as error:raise ValueError('Expected parameter names') from error
    _check(len(names)>0 and all(isinstance(x,str) and len(x)>0 for x in names))
    _check(len(set(names))==len(names));return names


def finite_difference_gradient(objective,parameters,relative_step=1e-5):
    """Central finite differences with actual unequal floating-point step sizes; 2p+1 calls."""
    _check(callable(objective));x=_vector(parameters);step,=_finite(relative_step);_check(0<step<=.1)
    _check(len(x)<=(2147483647-1)//2)
    f0=_finite(objective(x[:]))[0];gradient=[];forward=[];backward=[]
    for i,value in enumerate(x):
        h=step*max(1,abs(value));xp=value+h;xm=value-h
        _check(math.isfinite(xp) and math.isfinite(xm) and xm<value<xp)
        hf=xp-value;hb=value-xm
        plus=x[:];minus=x[:];plus[i]=xp;minus[i]=xm
        fp=_finite(objective(plus))[0];fm=_finite(objective(minus))[0]
        sf,sb=_finite(normal_residual(fp,f0,hf),normal_residual(f0,fm,hb))
        derivative=_finite((hb/(hf+hb))*sf+(hf/(hf+hb))*sb)[0]
        gradient.append(derivative);forward.append(hf);backward.append(hb)
    return dict(parameters=x,objective=f0,gradient=gradient,forward_steps=forward,backward_steps=backward,evaluations=2*len(x)+1,relative_step=step)


def check_gradient(analytic,numerical,absolute_tolerance=1e-5,relative_tolerance=1e-4):
    """Compare matched gradients in the same ordered optimizer coordinates."""
    analytic=_vector(analytic);numerical=_vector(numerical);atol,rtol=_finite(absolute_tolerance,relative_tolerance)
    _check(len(analytic)==len(numerical) and atol>=0 and 0<=rtol<1 and (atol>0 or rtol>0))
    errors=[];tolerances=[];scaled=[]
    for a,n in zip(analytic,numerical):
        e=abs(a-n);t=atol+rtol*max(abs(a),abs(n));_check(math.isfinite(t))
        errors.append(e);tolerances.append(t);scaled.append(abs(normal_residual(a,n,t)) if t>0 else (0.0 if e==0 else math.inf))
    return dict(analytic=analytic,numerical=numerical,absolute_errors=errors,tolerances=tolerances,scaled_errors=scaled,
                absolute_tolerance=atol,relative_tolerance=rtol,passed=all(e<=t for e,t in zip(errors,tolerances)))


def parameter_bound_diagnostics(parameters,lower,upper,tolerance=1e-6):
    """Closed-bound distances and proximity flags in the supplied parameter units."""
    x=_vector(parameters)
    try:lower=list(lower);upper=list(upper)
    except TypeError as error:raise ValueError('Expected bound vectors') from error
    _check(len(lower)==len(upper)==len(x))
    # Infinite endpoints are allowed only on their respective open sides.
    from numbers import Real
    _check(all(isinstance(v,Real) and not isinstance(v,bool) for v in lower+upper))
    try:lower=[float(v) for v in lower];upper=[float(v) for v in upper]
    except (ValueError,OverflowError) as error:raise ValueError('Invalid bound') from error
    t,=_finite(tolerance);_check(0<=t<1)
    dl=[];du=[];nl=[];nu=[];fixed=[]
    for v,l,u in zip(x,lower,upper):
        _check(not math.isnan(l) and not math.isnan(u) and l!=math.inf and u!=-math.inf and l<=v<=u)
        dl.append(v-l);du.append(u-v);fixed.append(l==u)
        nl.append(math.isfinite(l) and v-l<=t*max(1,abs(v),abs(l)))
        nu.append(math.isfinite(u) and u-v<=t*max(1,abs(v),abs(u)))
    return dict(parameters=x,lower=lower,upper=upper,lower_distances=dl,upper_distances=du,near_lower=nl,near_upper=nu,
                fixed=fixed,tolerance=t,any_near_boundary=any(nl) or any(nu))


def _count(value):
    value,=_finite(value);_check(-1<=value<=2147483647 and value.is_integer());return int(value)


def make_fit_result(parameter_names,parameters,optimizer_parameters,objective,reported_objective,gradient,
                    optimizer,backend_status,message,iterations,evaluations,gradient_tolerance=1e-5,objective_tolerance=1e-8):
    """Canonical fit accounting; backend success and independent first-order checks stay separate."""
    names=_names(parameter_names);p=_vector(parameters);u=_vector(optimizer_parameters)
    _check(len(names)==len(p)==len(u))
    _check(isinstance(optimizer,str) and len(optimizer)>0 and isinstance(message,str))
    _check(isinstance(backend_status,str) and backend_status in ('converged','iteration_limit','evaluation_limit','failed','unknown'))
    _check(isinstance(objective,dict))
    try:canonical=assemble_objective(objective['names'],objective['contributions'],objective['weights'])
    except (KeyError,TypeError) as error:raise ValueError('Invalid objective accounting') from error
    from numbers import Real
    _check(isinstance(reported_objective,Real) and not isinstance(reported_objective,bool))
    try:reported=float(reported_objective)
    except (ValueError,OverflowError) as error:raise ValueError('Invalid reported objective') from error
    _check(not math.isnan(reported) and reported!=-math.inf)
    g=None if gradient is None else _vector(gradient);_check(g is None or len(g)==len(p))
    gtol,otol=_finite(gradient_tolerance,objective_tolerance);_check(gtol>=0 and 0<=otol<1)
    total=canonical['total'];available=g is not None;norm=max(map(abs,g)) if available else None
    consistent=math.isfinite(total) and math.isfinite(reported) and abs(total-reported)<=otol*max(1,abs(total),abs(reported))
    small=available and norm<=gtol;passed=consistent and small
    return dict(parameter_names=names,parameters=p,optimizer_parameters=u,objective=canonical,reported_objective=reported,
                gradient=g,gradient_inf_norm=norm,optimizer=optimizer,backend_status=backend_status,message=message,
                iterations=_count(iterations),evaluations=_count(evaluations),gradient_tolerance=gtol,objective_tolerance=otol,
                objective_consistent=consistent,gradient_available=available,gradient_small=small,diagnostics_passed=passed,
                converged=backend_status=='converged' and passed)


def box_gradient_diagnostics(parameters,gradient,lower,upper,gradient_tolerance=1e-5):
    """Exact-active-bound first-order residual for minimization; not a minimum certificate."""
    bounds=parameter_bound_diagnostics(parameters,lower,upper,0)
    x=bounds['parameters'];g=_vector(gradient);tol,=_finite(gradient_tolerance)
    _check(len(x)==len(g) and tol>=0)
    lower=bounds['lower'];upper=bounds['upper']
    al=[v==l for v,l in zip(x,lower)];au=[v==u for v,u in zip(x,upper)]
    fixed=bounds['fixed']
    residual=[0.0 if f else min(v,0.0) if l else max(v,0.0) if u else v
              for v,l,u,f in zip(g,al,au,fixed)]
    norm=max(map(abs,residual))
    return dict(parameters=x,gradient=g,lower=lower,upper=upper,active_lower=al,active_upper=au,fixed=fixed,
                kkt_gradient=residual,gradient_inf_norm=max(map(abs,g)),kkt_inf_norm=norm,
                gradient_tolerance=tol,stationary=norm<=tol)


__all__=['finite_difference_gradient','check_gradient','parameter_bound_diagnostics','make_fit_result','box_gradient_diagnostics']

"""Gaussian log-recruitment deviations from supplied innovations; specs/stochastic_recruitment.md."""
import math
from .observations import _check,_finite,_sum,normal_residual,normal_nll
from .population import _vector,_exp
from .estimation import assemble_objective


def _signed_vector(values):
    try:values=list(values)
    except TypeError as error:raise ValueError('Expected a finite real vector') from error
    _check(len(values)>0)
    return [_finite(x)[0] for x in values]


def _parameters(sigma,rho,initialization,initial):
    sigma,rho,initial=_finite(sigma,rho,initial)
    _check(sigma>=0 and abs(rho)<1)
    _check(isinstance(initialization,str) and initialization in ('stationary','conditional'))
    _check(initialization!='stationary' or initial==0)
    first_sd=sigma/math.sqrt((1-rho)*(1+rho)) if initialization=='stationary' else sigma
    _check(math.isfinite(first_sd) and math.isfinite(first_sd*first_sd) and math.isfinite(sigma*sigma))
    return sigma,rho,initialization,initial,first_sd


def _build(values,sigma,rho,initialization,initial,generated):
    values=_signed_vector(values);sigma,rho,initialization,initial,first_sd=_parameters(sigma,rho,initialization,initial)
    deviations=[];conditional=[];sds=[];means=[];variances=[];innovations=[]
    previous=initial;mu=initial;variance=0.0
    for i,x in enumerate(values):
        cm=0.0 if i==0 and initialization=='stationary' else rho*previous
        sd=first_sd if i==0 else sigma
        mu=0.0 if initialization=='stationary' else rho*mu
        variance=first_sd*first_sd if initialization=='stationary' else (rho*rho)*variance+sigma*sigma
        _check(math.isfinite(variance))
        value=_finite(cm+sd*x)[0] if generated else x
        z=x if generated else normal_residual(value,cm,sd)
        deviations.append(value);conditional.append(cm);sds.append(sd);means.append(mu);variances.append(variance);innovations.append(z)
        previous=value
    return dict(sigma=sigma,rho=rho,initialization=initialization,initial=initial,
                deviations=deviations,conditional_means=conditional,innovation_sds=sds,
                marginal_means=means,marginal_variances=variances,standardized_innovations=innovations)


def recruitment_deviation_path(innovations,sigma,rho=0.0,initialization='stationary',initial=0.0):
    """Generate log deviations from standard normal innovations; sigma is innovation SD."""
    return _build(innovations,sigma,rho,initialization,initial,True)


def recruitment_deviation_diagnostics(deviations,sigma,rho=0.0,initialization='stationary',initial=0.0):
    """Recover innovations and full Gaussian density terms; requires sigma>0."""
    sigma,=_finite(sigma);_check(sigma>0)
    path=_build(deviations,sigma,rho,initialization,initial,False)
    terms=[normal_nll(e,m,s) for e,m,s in zip(path['deviations'],path['conditional_means'],path['innovation_sds'])]
    total=assemble_objective([f'deviation_{i+1}' for i in range(len(terms))],terms)['total']
    return dict(path=path,nll_by_year=terms,total_nll=total)


def recruitment_deviation_nll(deviations,sigma,rho=0.0,initialization='stationary',initial=0.0):
    """Full joint density NLL of log deviations, not a density on recruitment amounts."""
    return recruitment_deviation_diagnostics(deviations,sigma,rho,initialization,initial)['total_nll']


def apply_recruitment_deviations(baseline,deviations,marginal_means,marginal_variances,parameterization='mean'):
    """Scale a mean/median baseline using explicitly supplied Gaussian marginal moments."""
    baseline=_vector(baseline);deviations=_signed_vector(deviations);means=_signed_vector(marginal_means);variances=_vector(marginal_variances)
    _check(len(baseline)==len(deviations)==len(means)==len(variances))
    _check(isinstance(parameterization,str) and parameterization in ('mean','median'))
    result=[]
    for b,e,m,v in zip(baseline,deviations,means,variances):
        if b==0 or (e==m and (parameterization=='median' or v==0)):
            result.append(b);continue
        terms=[math.log(b),e,-m,-v/2 if parameterization=='mean' else 0.0]
        scale=max(map(abs,terms));logvalue=scale*_sum(x/scale for x in terms) if scale else 0.0
        _check(not math.isnan(logvalue));result.append(_exp(logvalue))
    return result


def stochastic_recruitment(baseline,innovations,sigma,rho=0.0,initialization='stationary',initial=0.0,parameterization='mean'):
    """Recruitment amounts and path metadata; no internal RNG or stock–recruit timing."""
    baseline=_vector(baseline);path=recruitment_deviation_path(innovations,sigma,rho,initialization,initial)
    values=apply_recruitment_deviations(baseline,path['deviations'],path['marginal_means'],path['marginal_variances'],parameterization)
    return dict(baseline=baseline,parameterization=parameterization,path=path,recruitment=values)


__all__=['recruitment_deviation_path','recruitment_deviation_diagnostics','recruitment_deviation_nll',
         'apply_recruitment_deviations','stochastic_recruitment']

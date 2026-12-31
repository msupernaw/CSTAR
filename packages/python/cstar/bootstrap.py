"""Supplied-fit bootstrap intervals; specs/bootstrap.md. No simulation or optimization."""
import math
from numbers import Real
from .observations import _check,_finite,_sum


def bootstrap_interval(estimate,replicate_estimates,accepted,confidence=.95,method='percentile'):
    """Type-7 percentile/basic intervals and accepted-fit diagnostics; failures stay explicit."""
    point,level=_finite(estimate,confidence)
    _check(0<level<1 and isinstance(method,str) and method in ('percentile','basic'))
    try:values=list(replicate_estimates);flags=list(accepted)
    except TypeError as error:raise ValueError('Expected replicate vectors') from error
    _check(0<len(values)==len(flags)<=2147483647 and all(isinstance(v,bool) for v in flags))
    _check(all(isinstance(v,Real) and not isinstance(v,bool) for v in values))
    try:values=[float(v) for v in values]
    except (ValueError,OverflowError) as error:raise ValueError('Invalid bootstrap estimate') from error
    _check(all(math.isfinite(v) or (math.isnan(v) and not a) for v,a in zip(values,flags)))
    successful=[v for v,a in zip(values,flags) if a];n=len(successful)
    result=dict(estimate=point,replicate_estimates=values,accepted=flags,successful_estimates=successful,
                attempted=len(values),successful=n,failed=len(values)-n,confidence=level,method=method,
                bootstrap_mean=None,bias=None,standard_error=None,bias_mc_standard_error=None,
                lower=None,upper=None,status='insufficient_success',usable=False)
    if not n:return result
    peak=max(map(abs,successful));scaled=[v/peak for v in successful] if peak else [0.0]*n
    total=_sum(successful)
    mean=total/n if math.isfinite(total) else _sum(v/n for v in successful)
    if not math.isfinite(mean):mean=(_sum(scaled)/n)*peak
    result['bootstrap_mean'],result['bias']=_finite(mean,mean-point)
    center=mean/peak if peak else 0.0
    if n<2:return result
    sd=_finite(peak*math.sqrt(_sum((v-center)**2 for v in scaled)/(n-1)))[0]
    ordered=sorted(successful);tail=(1-level)/2;h=(n-1)*tail;index=math.floor(h);fraction=h-index
    def quantile(sequence):
        return _finite(sequence[index]*(1-fraction)+sequence[index+1]*fraction)[0]
    lower=quantile(ordered);upper=quantile(ordered[::-1])
    if method=='basic':lower,upper=_finite(point+(point-upper),point+(point-lower))
    result.update(standard_error=sd,bias_mc_standard_error=sd/math.sqrt(n),lower=lower,upper=upper,
                  status='ok' if n==len(values) else 'partial',usable=True)
    return result


__all__=['bootstrap_interval']

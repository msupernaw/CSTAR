"""Scalar parameter transforms and named objectives; specs/estimation.md."""
import math
from numbers import Real
from .observations import _check,_finite,_sum
from .population import _vector


def _bounds(lower,upper):
    lower,upper=_finite(lower,upper);_check(lower<upper)
    return lower,upper


def _logdistance(upper,lower):
    distance=upper-lower
    return math.log(distance) if math.isfinite(distance) else math.log(upper/2-lower/2)+math.log(2)


def positive_transform(unconstrained):
    """exp(u), requiring a finite strictly positive representable result."""
    u,=_finite(unconstrained)
    try:value=math.exp(u)
    except OverflowError as error:raise ValueError('Transform exceeds double range') from error
    _check(math.isfinite(value) and value>0)
    return value


def inverse_positive_transform(value):
    """log(value), with value finite and strictly positive."""
    value,=_finite(value);_check(value>0)
    return math.log(value)


def bounded_transform(unconstrained,lower,upper):
    """lower+(upper-lower)*logistic(u); rounded endpoints are errors."""
    u,=_finite(unconstrained);lower,upper=_bounds(lower,upper)
    tail=math.exp(-abs(u));tail/=1+tail;width=upper-lower
    if math.isfinite(width):value=upper-width*tail if u>=0 else lower+width*tail
    else:value=lower*tail+upper*(1-tail) if u>=0 else lower*(1-tail)+upper*tail
    _check(math.isfinite(value) and lower<value<upper)
    return value


def inverse_bounded_transform(value,lower,upper):
    """log(value-lower)-log(upper-value) on the strict open interval."""
    value,=_finite(value);lower,upper=_bounds(lower,upper);_check(lower<value<upper)
    return _logdistance(value,lower)-_logdistance(upper,value)


def positive_log_jacobian(unconstrained):
    """log|d exp(u)/du|=u; never added to an objective implicitly."""
    return _finite(unconstrained)[0]


def bounded_log_jacobian(unconstrained,lower,upper):
    """Log absolute forward Jacobian of the bounded logistic transform."""
    u,=_finite(unconstrained);lower,upper=_bounds(lower,upper)
    return (_logdistance(upper,lower)-abs(u))-2*math.log1p(math.exp(-abs(u)))


def assemble_objective(names,contributions,weights=None):
    """Return ordered raw/weighted terms and their total. Zero weights disable +Inf terms.

    Contributions may be signed finite values or +Inf; NaN and -Inf are errors.
    No Jacobian, prior, normalization or missing-value handling is implicit.
    """
    _check(not isinstance(names,str))
    try:names=list(names);contributions=list(contributions)
    except TypeError as error:raise ValueError('Expected names and contributions') from error
    _check(len(names)>0 and len(names)==len(contributions) and all(isinstance(n,str) and len(n)>0 for n in names))
    _check(len(set(names))==len(names))
    _check(all(isinstance(v,Real) and not isinstance(v,bool) for v in contributions))
    try:contributions=[float(v) for v in contributions]
    except (ValueError,OverflowError) as error:raise ValueError('Input outside double range') from error
    _check(all(not math.isnan(v) and v!=-math.inf for v in contributions))
    weights=[1.0]*len(names) if weights is None else _vector(weights)
    _check(len(weights)==len(names));weighted=[]
    for v,w in zip(contributions,weights):
        term=0.0 if w==0 else v*w
        _check(math.isinf(v) or math.isfinite(term))
        weighted.append(term)
    if math.inf in weighted:total=math.inf
    else:
        scale=max(map(abs,weighted));total=scale*_sum(v/scale for v in weighted) if scale else 0.0
        _check(not math.isnan(total) and total!=-math.inf)
    return {'names':names,'contributions':contributions,'weights':weights,'weighted_contributions':weighted,'total':total}


__all__=['positive_transform','inverse_positive_transform','bounded_transform','inverse_bounded_transform',
         'positive_log_jacobian','bounded_log_jacobian','assemble_objective']

# Scalar parameter transforms and named objectives; specs/estimation.md.
function _est_bounds(lower,upper)
    lower,upper=_obs_finite(lower,upper);_obs_check(lower<upper);return lower,upper
end
function _est_logdistance(upper,lower)
    distance=upper-lower
    return isfinite(distance) ? log(distance) : log(upper/2-lower/2)+log(2)
end
"""exp(u), rejecting nonpositive or nonfinite rounded results."""
function positive_transform(unconstrained)
    u,=_obs_finite(unconstrained);value=exp(u);_obs_check(isfinite(value)&&value>0);return value
end
function inverse_positive_transform(value)
    value,=_obs_finite(value);_obs_check(value>0);return log(value)
end
"""Open-interval logistic transform; rounded endpoints are errors."""
function bounded_transform(unconstrained,lower,upper)
    u,=_obs_finite(unconstrained);lower,upper=_est_bounds(lower,upper)
    tail=exp(-abs(u));tail/=1+tail;width=upper-lower
    if isfinite(width)
        value=u>=0 ? upper-width*tail : lower+width*tail
    else
        value=u>=0 ? lower*tail+upper*(1-tail) : lower*(1-tail)+upper*tail
    end
    _obs_check(isfinite(value)&&lower<value<upper);return value
end
function inverse_bounded_transform(value,lower,upper)
    value,=_obs_finite(value);lower,upper=_est_bounds(lower,upper);_obs_check(lower<value<upper)
    return _est_logdistance(value,lower)-_est_logdistance(upper,value)
end
positive_log_jacobian(unconstrained)=_obs_finite(unconstrained)[1]
function bounded_log_jacobian(unconstrained,lower,upper)
    u,=_obs_finite(unconstrained);lower,upper=_est_bounds(lower,upper)
    return (_est_logdistance(upper,lower)-abs(u))-2*log1p(exp(-abs(u)))
end
"""Ordered raw/weighted terms and total; no implicit Jacobians or priors."""
function assemble_objective(names,contributions,weights=nothing)
    _obs_check(names isa AbstractVector && !isempty(names) && all(n->n isa AbstractString && !isempty(n),names))
    _obs_check(length(unique(names))==length(names))
    _obs_check(contributions isa AbstractVector && length(contributions)==length(names) && all(v->v isa Real && !(v isa Bool),contributions))
    converted=Float64.(contributions);_obs_check(all(!isinf(w)||isinf(v) for (v,w) in zip(contributions,converted)))
    contributions=converted;_obs_check(all(v->!isnan(v)&&v!=-Inf,contributions))
    weights=weights===nothing ? ones(length(names)) : _pop_vector(weights);_obs_check(length(weights)==length(names))
    weighted=Float64[]
    for (v,w) in zip(contributions,weights)
        term=w==0 ? 0.0 : v*w;_obs_check(isinf(v)||isfinite(term));push!(weighted,term)
    end
    if Inf in weighted
        total=Inf
    else
        scale=maximum(abs,weighted);total=scale==0 ? 0.0 : scale*_obs_sum(v/scale for v in weighted)
        _obs_check(!isnan(total)&&total!=-Inf)
    end
    return (names=String.(names),contributions=copy(contributions),weights=copy(weights),weighted_contributions=weighted,total=total)
end

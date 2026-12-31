# Native survey observations, full likelihoods and residuals; specs/observations.md.
const _obs_half=0.9189385332046727417803297364056176
const _obs_max_sample=9007199254740991.0
_obs_check(x)=x || throw(ArgumentError("Input outside the observation model domain"))
function _obs_finite(values...)
    _obs_check(all(x -> x isa Real && !(x isa Bool),values))
    result=Float64.(values);_obs_check(all(isfinite,result));return result
end
function _obs_sum(values)
    total=0.0;correction=0.0
    for x in values
        updated=total+x;correction+=abs(total)>=abs(x) ? (total-updated)+x : (x-updated)+total;total=updated
    end
    return total+correction
end
function _obs_logtotal(terms)
    terms=[x for x in terms if x != -Inf]
    isempty(terms) && return -Inf
    peak=maximum(terms);return peak+log(_obs_sum(exp.(terms.-peak)))
end
"""Instantaneous survey index at supplied annual time, with scalar catchability and numbers/biomass units."""
function survey_index(numbers,total,selectivity,weights,survey_time,catchability=1,index_type="numbers")
    _obs_check(index_type isa AbstractString && index_type in ("numbers","biomass"))
    numbers=_pop_vector(numbers);total=_pop_vector(total);selectivity=_pop_vector(selectivity);weights=_pop_vector(weights)
    _obs_check(length(numbers)==length(total)==length(selectivity)==length(weights))
    time,q=_pop_scalar(survey_time,catchability);_obs_check(time<=1)
    logs=[n>0 && s>0 ? log(n)+log(s)-z*time : -Inf for (n,s,z) in zip(numbers,selectivity,total)]
    index_logs=[q>0 && (index_type=="numbers" || w>0) ? l+log(q)+(index_type=="biomass" ? log(w) : 0) : -Inf for (l,w) in zip(logs,weights)]
    return (survey_time=time,catchability=q,index_type=index_type,
            numbers_at_survey=[survivors_at_time(n,z,time) for (n,z) in zip(numbers,total)],
            vulnerable_numbers_at_age=_pop_exp.(logs),index_at_age=_pop_exp.(index_logs),expected_index=_pop_exp(_obs_logtotal(index_logs)))
end
"""Normalize finite nonnegative expected age values; all-zero or empty input is invalid."""
function age_composition(values)
    values=_pop_vector(values);peak=maximum(values);_obs_check(peak>0);scaled=values./peak
    return scaled./_obs_sum(scaled)
end
"""Signed standardized normal residual; finite inputs may yield signed infinity for extreme residuals."""
function normal_residual(observed,expected,sd)
    observed,expected,sd=_obs_finite(observed,expected,sd);_obs_check(sd>0);difference=observed-expected
    return isfinite(difference) ? difference/sd : observed/sd-expected/sd
end
"""Full scalar normal negative log density, including all normalizing constants."""
function normal_nll(observed,expected,sd)
    z=normal_residual(observed,expected,sd);return log(sd)+_obs_half+0.5*z*z
end
"""Standardized log residual; expected is arithmetic mean by default or explicitly median."""
function lognormal_residual(observed,expected,sdlog,parameterization="mean")
    _obs_check(parameterization isa AbstractString && parameterization in ("mean","median"))
    observed,expected,sdlog=_obs_finite(observed,expected,sdlog);_obs_check(observed>0 && expected>0 && sdlog>0)
    return (log(observed)-log(expected))/sdlog+(parameterization=="mean" ? sdlog/2 : 0)
end
"""Full lognormal negative log density, including the log(observed) Jacobian."""
function lognormal_nll(observed,expected,sdlog,parameterization="mean")
    z=lognormal_residual(observed,expected,sdlog,parameterization);return log(observed)+log(sdlog)+_obs_half+0.5*z*z
end
function _obs_counts(values)
    values=_pop_vector(values);sample=0.0
    for x in values
        _obs_check(x==floor(x) && x<=_obs_max_sample && x<=_obs_max_sample-sample);sample+=x
    end
    return (values=values,n=sample)
end
function _obs_probabilities(values)
    values=_pop_vector(values);_obs_check(all(p -> p<=1,values))
    delta=_obs_sum(vcat(values,-1.0));_obs_check(abs(delta)<=1e-12)
    return (raw=values,delta=delta,normalized=values./(1+delta))
end
function _obs_bd0(x,mean)
    x==0 && return mean
    if abs(x-mean)<0.1*(x+mean)
        v=(x-mean)/(x+mean);square=v*v;result=(x-mean)*v;term=2*x*v
        for j in 1:1000
            term*=square;updated=result+term/(2*j+1)
            updated==result && return result
            result=updated
        end
        return result
    end
    return x*(log(x)-log(mean))+mean-x
end
_obs_lgamma(x::Float64)=ccall((:lgamma,Base.Math.libm),Float64,(Float64,),x)
function _obs_stirling(x)
    x<=15 && return _obs_lgamma(x+1)-((x+0.5)*log(x)-x+_obs_half)
    inverse=1/x;square=inverse*inverse
    return inverse*(1/12-square*(1/360-square*(1/1260-square*(1/1680-square*(1/1188-square*691/360360)))))
end
"""Full multinomial NLL with integer counts and near-unit probabilities; zero-probability positive counts give +Inf."""
function multinomial_nll(counts,probabilities)
    c=_obs_counts(counts);p=_obs_probabilities(probabilities);_obs_check(length(c.values)==length(p.raw))
    c.n==0 && return 0.0
    any(ci>0 && pi==0 for (ci,pi) in zip(c.values,p.raw)) && return Inf
    positive=findall(x -> x>0,c.values)
    length(positive)==1 && return max(0.0,-c.n*(log(p.raw[first(positive)])-log1p(p.delta)))
    deviance=_obs_sum([_obs_bd0(ci,c.n*pi) for (ci,pi) in zip(c.values,p.raw) if pi>0])
    d=p.delta;correction=c.n*(-d*d/2+d*d*d/3-d*d*d*d/4)
    logs=_obs_sum(log.(c.values[positive]));errors=_obs_sum(_obs_stirling.(c.values[positive]))-_obs_stirling(c.n)
    return max(0.0,_obs_sum([deviance,correction,(length(positive)-1)*_obs_half,0.5*(logs-log(c.n)),errors]))
end
function _obs_scaled_residual(difference,variance)
    variance==0 && return difference==0 ? 0.0 : copysign(Inf,difference)
    return difference/sqrt(variance)
end
"""Raw, Pearson and marginally standardized composition residuals; positive sample size required."""
function multinomial_residuals(counts,probabilities)
    c=_obs_counts(counts);p=_obs_probabilities(probabilities);_obs_check(length(c.values)==length(p.raw) && c.n>0)
    expected=c.n.*p.normalized;differences=c.values-expected
    return (sample_size=c.n,probabilities=p.normalized,observed_proportions=c.values./c.n,expected_counts=expected,raw_residuals=differences,
            pearson_residuals=[_obs_scaled_residual(d,e) for (d,e) in zip(differences,expected)],
            standardized_residuals=[_obs_scaled_residual(d,e*(1-x)) for (d,e,x) in zip(differences,expected,p.normalized)])
end

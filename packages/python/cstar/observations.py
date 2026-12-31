"""Survey observations, full likelihoods and residuals; specs/observations.md."""
import math
from numbers import Real
from .population import _vector, _scalar, _exp, survivors_at_time

_HALF_LOG_2PI=0.9189385332046727417803297364056176
_MAX_SAMPLE=9007199254740991


def _check(condition):
    if not condition:
        raise ValueError("Input outside the observation model domain")


def _finite(*values):
    _check(all(isinstance(x,Real) and not isinstance(x,bool) for x in values))
    try:
        result=tuple(float(x) for x in values)
    except (ValueError,OverflowError) as error:
        raise ValueError("Input outside double range") from error
    _check(all(map(math.isfinite,result)))
    return result


def _sum(values):
    total=correction=0.0
    for value in values:
        updated=total+value
        correction+=((total-updated)+value if abs(total)>=abs(value) else (value-updated)+total)
        total=updated
    return total+correction


def _logtotal(terms):
    terms=[x for x in terms if x != -math.inf]
    if not terms:
        return -math.inf
    peak=max(terms)
    return peak+math.log(_sum(math.exp(x-peak) for x in terms))


def survey_index(numbers,total,selectivity,weights,survey_time,catchability=1.0,index_type="numbers"):
    """Instantaneous survey index with explicit annual timing and scalar catchability.

    Returns age-specific abundance/vulnerability/index values and their index total.
    """
    _check(isinstance(index_type,str) and index_type in ('numbers','biomass'))
    numbers,total,selectivity,weights=map(_vector,(numbers,total,selectivity,weights))
    _check(len(numbers)==len(total)==len(selectivity)==len(weights))
    time,q=_scalar(survey_time,catchability);_check(time<=1)
    logs=[math.log(n)+math.log(s)-z*time if n>0 and s>0 else -math.inf
          for n,s,z in zip(numbers,selectivity,total)]
    index_logs=[l+math.log(q)+(math.log(w) if index_type=='biomass' else 0.0)
                if q>0 and (index_type=='numbers' or w>0) else -math.inf for l,w in zip(logs,weights)]
    return {'survey_time':time,'catchability':q,'index_type':index_type,
            'numbers_at_survey':[survivors_at_time(n,z,time) for n,z in zip(numbers,total)],
            'vulnerable_numbers_at_age':[_exp(x) for x in logs],
            'index_at_age':[_exp(x) for x in index_logs], 'expected_index':_exp(_logtotal(index_logs))}


def age_composition(values):
    """Normalize finite nonnegative expected age values; reject all-zero/empty input."""
    values=_vector(values);peak=max(values);_check(peak>0)
    scaled=[x/peak for x in values];denominator=_sum(scaled)
    return [x/denominator for x in scaled]


def normal_residual(observed,expected,sd):
    """Standardized normal residual (observed-expected)/sd; sd>0."""
    observed,expected,sd=_finite(observed,expected,sd);_check(sd>0)
    difference=observed-expected
    return difference/sd if math.isfinite(difference) else observed/sd-expected/sd


def normal_nll(observed,expected,sd):
    """Full scalar normal negative log density, including log(sd) and log(2*pi)/2."""
    z=normal_residual(observed,expected,sd)
    return math.log(sd)+_HALF_LOG_2PI+0.5*z*z


def lognormal_residual(observed,expected,sdlog,parameterization="mean"):
    """Standardized log residual; expected is arithmetic mean by default or explicit median."""
    _check(isinstance(parameterization,str) and parameterization in ('mean','median'))
    observed,expected,sdlog=_finite(observed,expected,sdlog)
    _check(observed>0 and expected>0 and sdlog>0)
    return (math.log(observed)-math.log(expected))/sdlog+(sdlog/2 if parameterization=='mean' else 0.0)


def lognormal_nll(observed,expected,sdlog,parameterization="mean"):
    """Full lognormal negative log density; includes log(observed) Jacobian."""
    z=lognormal_residual(observed,expected,sdlog,parameterization)
    return math.log(observed)+math.log(sdlog)+_HALF_LOG_2PI+0.5*z*z


def _counts(values):
    values=_vector(values);sample=0
    for value in values:
        _check(value.is_integer() and value<=_MAX_SAMPLE)
        sample+=int(value);_check(sample<=_MAX_SAMPLE)
    return values,sample


def _probabilities(values):
    values=_vector(values);_check(all(p<=1 for p in values))
    delta=_sum(values+[-1.0]);_check(abs(delta)<=1e-12)
    return values,delta,[p/(1+delta) for p in values]


def _bd0(x,mean):
    if x==0:
        return mean
    if abs(x-mean)<0.1*(x+mean):
        v=(x-mean)/(x+mean);square=v*v;result=(x-mean)*v;term=2*x*v
        for j in range(1,1001):
            term*=square;updated=result+term/(2*j+1)
            if updated==result:
                return result
            result=updated
        return result
    return x*(math.log(x)-math.log(mean))+mean-x


def _stirling_error(x):
    if x<=15:
        return math.lgamma(x+1)-((x+0.5)*math.log(x)-x+_HALF_LOG_2PI)
    inverse=1/x;square=inverse*inverse
    return inverse*(1/12-square*(1/360-square*(1/1260-square*(1/1680-square*(1/1188-square*691/360360)))))


def multinomial_nll(counts,probabilities):
    """Full multinomial negative log probability for integer counts, including its combinatorial constant.

    Probabilities must sum to one within 1e-12; accepted roundoff is normalized.
    A positive count at exact zero probability yields +Inf, not a pseudocount.
    """
    counts,n=_counts(counts);raw,delta,normalized=_probabilities(probabilities)
    _check(len(counts)==len(raw))
    if n==0:
        return 0.0
    if any(c>0 and p==0 for c,p in zip(counts,raw)):
        return math.inf
    positive=[i for i,c in enumerate(counts) if c>0]
    if len(positive)==1:
        return max(0.0,-n*(math.log(raw[positive[0]])-math.log1p(delta)))
    deviance=_sum(_bd0(c,n*p) for c,p in zip(counts,raw) if p>0)
    # log(1+delta)-delta series preserves tiny probability-normalization corrections.
    correction=n*(-delta*delta/2+delta*delta*delta/3-delta**4/4)
    logs=_sum(math.log(counts[i]) for i in positive)
    errors=_sum(_stirling_error(counts[i]) for i in positive)-_stirling_error(n)
    return max(0.0,_sum([deviance,correction,(len(positive)-1)*_HALF_LOG_2PI,0.5*(logs-math.log(n)),errors]))


def _scaled_residual(difference,variance):
    if variance==0:
        return 0.0 if difference==0 else math.copysign(math.inf,difference)
    return difference/math.sqrt(variance)


def multinomial_residuals(counts,probabilities):
    """Count, Pearson and marginally standardized residuals; requires positive sample size.

    Matching zero-variance cells return zero; mismatches return signed infinity.
    """
    counts,n=_counts(counts);raw,delta,p=_probabilities(probabilities)
    _check(len(counts)==len(p) and n>0)
    expected=[n*x for x in p];differences=[c-e for c,e in zip(counts,expected)]
    return {'sample_size':n,'probabilities':p,'observed_proportions':[c/n for c in counts],
            'expected_counts':expected,'raw_residuals':differences,
            'pearson_residuals':[_scaled_residual(d,e) for d,e in zip(differences,expected)],
            'standardized_residuals':[_scaled_residual(d,e*(1-x)) for d,e,x in zip(differences,expected,p)]}


__all__=['survey_index','age_composition','normal_nll','lognormal_nll','normal_residual','lognormal_residual',
         'multinomial_nll','multinomial_residuals']

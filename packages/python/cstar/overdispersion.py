"""Dirichlet–multinomial observations; specs/overdispersion.md."""
import math
from .observations import (_check,_finite,_counts,_probabilities,_sum,
                           _scaled_residual,multinomial_nll)


def _concentration(value):
    value,=_finite(value);_check(value>0)
    return value


def _inflation(n,theta):
    return 1+(n-1)/(1+theta)


def dirichlet_multinomial_effective_sample_size(sample_size,concentration):
    """Variance-matched multinomial sample size; n=0 returns zero."""
    values,n=_counts([sample_size]);theta=_concentration(concentration)
    return n/_inflation(n,theta) if n else 0.0


def _softplus(x):
    return max(x,0)+math.log1p(math.exp(-abs(x)))


def _rising_correction(logalpha,count):
    return _sum(_softplus(math.log(j)-logalpha) for j in range(1,int(count)))


def _factorial_ratio(logalpha,count):
    if count==0:
        return 0.0
    alpha=math.exp(logalpha)
    return _sum([logalpha,*[math.log1p((alpha-1)/(j+1)) for j in range(1,int(count))]])


def dirichlet_multinomial_nll(counts,probabilities,concentration):
    """Full Dirichlet–multinomial NLL; theta is total concentration, n<=1,000,000.

    Structural zero probabilities follow the multinomial boundary convention.
    """
    counts,n=_counts(counts);raw,delta,p=_probabilities(probabilities);theta=_concentration(concentration)
    _check(len(counts)==len(p) and n<=1000000)
    if n==0:
        return 0.0
    if any(c>0 and q==0 for c,q in zip(counts,raw)):
        return math.inf
    if sum(q>0 for q in raw)==1:
        return 0.0
    occupied=[i for i,c in enumerate(counts) if c>0]
    if len(occupied)==1:
        i=occupied[0];missing=_sum([q for j,q in enumerate(raw) if j!=i])/(1+delta)
        alpha=theta*p[i]
        return max(0.0,_sum([-math.log(raw[i])+math.log1p(delta),
                           *[math.log1p((theta*missing)/(alpha+j)) for j in range(1,n)]]))
    lt=math.log(theta);ld=math.log1p(delta)
    if theta>=n:
        value=_sum([multinomial_nll(counts,raw),_rising_correction(lt,n),
                    *[-_rising_correction(lt+math.log(q)-ld,c) for c,q in zip(counts,raw) if c>0]])
    else:
        value=_sum([_factorial_ratio(lt,n),
                    *[-_factorial_ratio(lt+math.log(q)-ld,c) for c,q in zip(counts,raw) if c>0]])
    return max(0.0,value)


def dirichlet_multinomial_residuals(counts,probabilities,concentration):
    """Marginal count diagnostics with Dirichlet–multinomial variance inflation."""
    counts,n=_counts(counts);raw,delta,p=_probabilities(probabilities);theta=_concentration(concentration)
    _check(len(counts)==len(p) and n>0)
    inflation=_inflation(n,theta);expected=[n*q for q in p]
    differences=[c-e for c,e in zip(counts,expected)]
    variances=[(e*(1-q))*inflation for e,q in zip(expected,p)]
    return {'sample_size':n,'concentration':theta,'variance_inflation':inflation,
            'effective_sample_size':n/inflation,'probabilities':p,
            'observed_proportions':[c/n for c in counts],'expected_counts':expected,
            'count_variances':variances,'raw_residuals':differences,
            'standardized_residuals':[_scaled_residual(d,v) for d,v in zip(differences,variances)]}


__all__=['dirichlet_multinomial_nll','dirichlet_multinomial_effective_sample_size',
         'dirichlet_multinomial_residuals']

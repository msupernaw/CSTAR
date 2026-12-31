# Native Dirichlet–multinomial observations; specs/overdispersion.md.
function _dm_concentration(x)
    v,=_obs_finite(x);_obs_check(v>0);return v
end
_dm_inflation(n,theta)=1+(n-1)/(1+theta)
"""Variance-matched multinomial sample size, with zero for n=0."""
function dirichlet_multinomial_effective_sample_size(sample_size,concentration)
    values,n=_obs_counts([sample_size]);theta=_dm_concentration(concentration)
    return n==0 ? 0.0 : n/_dm_inflation(n,theta)
end
_dm_softplus(x)=max(x,0)+log1p(exp(-abs(x)))
_dm_rising_correction(logalpha,count)=_obs_sum(_dm_softplus(log(j)-logalpha) for j in 1:(Int(count)-1))
function _dm_factorial_ratio(logalpha,count)
    count==0 && return 0.0
    alpha=exp(logalpha)
    return _obs_sum([logalpha;[log1p((alpha-1)/(j+1)) for j in 1:(Int(count)-1)]])
end
"""Full Dirichlet–multinomial NLL; concentration is total theta, n<=1,000,000."""
function dirichlet_multinomial_nll(counts,probabilities,concentration)
    counts,n=_obs_counts(counts);raw,delta,p=_obs_probabilities(probabilities);theta=_dm_concentration(concentration)
    _obs_check(length(counts)==length(p) && n<=1000000)
    n==0 && return 0.0
    any(c>0 && q==0 for (c,q) in zip(counts,raw)) && return Inf
    count(>(0),raw)==1 && return 0.0
    occupied=findall(>(0),counts)
    if length(occupied)==1
        i=occupied[1];missing=_obs_sum(q for (j,q) in enumerate(raw) if j!=i)/(1+delta);alpha=theta*p[i]
        return max(0.0,_obs_sum([-log(raw[i])+log1p(delta);[log1p((theta*missing)/(alpha+j)) for j in 1:(Int(n)-1)]]))
    end
    lt,ld=log(theta),log1p(delta)
    if theta>=n
        terms=[-_dm_rising_correction(lt+log(q)-ld,c) for (c,q) in zip(counts,raw) if c>0]
        value=_obs_sum([multinomial_nll(counts,raw);_dm_rising_correction(lt,n);terms])
    else
        terms=[-_dm_factorial_ratio(lt+log(q)-ld,c) for (c,q) in zip(counts,raw) if c>0]
        value=_obs_sum([_dm_factorial_ratio(lt,n);terms])
    end
    return max(0.0,value)
end
"""Marginal count diagnostics with Dirichlet–multinomial variance inflation."""
function dirichlet_multinomial_residuals(counts,probabilities,concentration)
    counts,n=_obs_counts(counts);raw,delta,p=_obs_probabilities(probabilities);theta=_dm_concentration(concentration)
    _obs_check(length(counts)==length(p) && n>0)
    inflation=_dm_inflation(n,theta);expected=n.*p;differences=counts.-expected
    variances=(expected.*(1 .-p)).*inflation
    return (sample_size=n,concentration=theta,variance_inflation=inflation,effective_sample_size=n/inflation,
            probabilities=p,observed_proportions=counts./n,expected_counts=expected,count_variances=variances,
            raw_residuals=differences,standardized_residuals=[_obs_scaled_residual(d,v) for (d,v) in zip(differences,variances)])
end

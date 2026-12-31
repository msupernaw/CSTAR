# True-age rows, observed-bin columns; specs/ageing_error.md.
"""Return a fresh row-stochastic matrix, normalizing only accepted 1e-12 roundoff."""
function validate_ageing_error(error_matrix)
    matrix=_pop_matrix(error_matrix);_obs_check(size(matrix,1)>0)
    for i in axes(matrix,1)
        matrix[i,:]=_obs_probabilities(matrix[i,:]).normalized
    end
    return matrix
end
"""Normal reading-error rows with full infinite tails; zero SD uses [lower,upper) bins."""
function ageing_error_normal(means,sds,edges)
    _obs_check(means isa AbstractVector && edges isa AbstractVector)
    means=[_obs_finite(x)[1] for x in means];sds=_pop_vector(sds)
    _obs_check(!isempty(means) && length(means)==length(sds) && length(edges)>=2)
    _obs_check(all(x->x isa Real && !(x isa Bool),edges));edges=Float64.(edges)
    _obs_check(first(edges)==-Inf && last(edges)==Inf && all(isfinite,edges[2:end-1]) && all(diff(edges).>0))
    matrix=[sd==0 ? Float64(lo<=m<hi) : _normal_interval(_standardize(lo,m,sd),_standardize(hi,m,sd))
            for (m,sd) in zip(means,sds), (lo,hi) in zip(edges,edges[2:end])]
    return validate_ageing_error(matrix)
end
"""Map expected true-age amounts to observed bins, retaining their units."""
function apply_ageing_error(values,error_matrix)
    values=_pop_vector(values);matrix=validate_ageing_error(error_matrix);_obs_check(length(values)==size(matrix,1))
    return [_pop_logsum([log(values[i])+log(matrix[i,j]) for i in eachindex(values) if values[i]>0 && matrix[i,j]>0]) for j in axes(matrix,2)]
end
"""Normalize expected true-age amounts and map to observed-bin probabilities."""
function observed_age_composition(values,error_matrix)
    return age_composition(apply_ageing_error(age_composition(values),error_matrix))
end
"""Compose true->intermediate and intermediate->observed conditional matrices."""
function compose_ageing_error(first,second)
    first=validate_ageing_error(first);second=validate_ageing_error(second);_obs_check(size(first,2)==size(second,1))
    result=[min(1.0,_obs_sum(first[i,k]*second[k,j] for k in axes(second,1))) for i in axes(first,1),j in axes(second,2)]
    return validate_ageing_error(result)
end

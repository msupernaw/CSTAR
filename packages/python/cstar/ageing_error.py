"""True-age rows, observed-bin columns; specs/ageing_error.md."""
import math
from numbers import Real
from .population import _vector,_matrix,_logsum
from .observations import _check,_finite,_probabilities,_sum,age_composition
from .life_history import _normal_interval,_standardize


def validate_ageing_error(error_matrix):
    """Return a fresh row-stochastic matrix; normalize only accepted 1e-12 roundoff."""
    matrix=_matrix(error_matrix);_check(len(matrix)>0)
    return [_probabilities(row)[2] for row in matrix]


def ageing_error_normal(means,sds,edges):
    """Normal reading-error rows; signed means, nonnegative SD, full infinite tails.

    Bins are [lower,upper); zero SD on an internal edge enters the higher bin.
    """
    try:
        means=list(means);sds=list(sds);edges=list(edges)
    except TypeError as error:
        raise ValueError('Expected vectors') from error
    _check(len(means)>0 and len(means)==len(sds) and len(edges)>=2)
    means=[_finite(x)[0] for x in means];sds=_vector(sds)
    _check(all(isinstance(x,Real) and not isinstance(x,bool) for x in edges))
    try:edges=[float(x) for x in edges]
    except (OverflowError,ValueError) as error:raise ValueError('Invalid bin edge') from error
    _check(edges[0]==-math.inf and edges[-1]==math.inf and all(math.isfinite(x) for x in edges[1:-1]))
    _check(all(a<b for a,b in zip(edges,edges[1:])))
    matrix=[]
    for mean,sd in zip(means,sds):
        matrix.append([float(lo<=mean<hi) if sd==0 else
                       _normal_interval(_standardize(lo,mean,sd),_standardize(hi,mean,sd))
                       for lo,hi in zip(edges,edges[1:])])
    return validate_ageing_error(matrix)


def apply_ageing_error(values,error_matrix):
    """Map nonnegative expected true-age amounts to observed bins; no normalization of amounts."""
    values=_vector(values);matrix=validate_ageing_error(error_matrix);_check(len(values)==len(matrix))
    return [_logsum([math.log(v)+math.log(row[j]) for v,row in zip(values,matrix) if v>0 and row[j]>0])
            for j in range(len(matrix[0]))]


def observed_age_composition(values,error_matrix):
    """Normalize expected true-age amounts and map to observed-bin probabilities."""
    return age_composition(apply_ageing_error(age_composition(values),error_matrix))


def compose_ageing_error(first,second):
    """Compose true->intermediate and intermediate->observed conditional matrices."""
    first=validate_ageing_error(first);second=validate_ageing_error(second)
    _check(len(first[0])==len(second))
    return validate_ageing_error([[min(1.0,_sum(row[k]*second[k][j] for k in range(len(second))))
                                  for j in range(len(second[0]))] for row in first])


__all__=['validate_ageing_error','ageing_error_normal','apply_ageing_error',
         'observed_age_composition','compose_ageing_error']

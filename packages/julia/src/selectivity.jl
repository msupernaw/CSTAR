# Native selectivity shapes and grid operations; see specs/selectivity.md.
_sel_check(condition) = condition || throw(ArgumentError("Input outside the selectivity domain"))
function _sel_finite(values...)
    _sel_check(all(x -> x isa Real && !(x isa Bool), values))
    converted = Float64.(values)
    _sel_check(all(isfinite, converted))
    return converted
end
function _sel_vector(values)
    _sel_check(values isa AbstractVector && !isempty(values))
    return collect(_sel_finite(values...))
end
function _sel_scaled_difference(x, center, scale)
    difference = x-center
    return isfinite(difference) ? scale*difference : scale*x-scale*center
end
function _sel_standardize(x, center, width)
    difference = x-center
    return isfinite(difference) ? difference/width : x/width-center/width
end
function _sel_sigmoid(z)
    z >= 0 && return 1/(1+exp(-z))
    value = exp(z)
    return value/(1+value)
end

"""selectivity_logistic(x, x50, slope): ascending logistic, positive slope. See specs/selectivity.md."""
function selectivity_logistic(x, x50, slope)
    x, x50, slope = _sel_finite(x, x50, slope)
    _sel_check(slope > 0)
    return _sel_sigmoid(_sel_scaled_difference(x, x50, slope))
end
"""selectivity_logistic95(x, x50, x95): selectivity 0.5 at x50, 0.95 at x95>x50."""
function selectivity_logistic95(x, x50, x95)
    x, x50, x95 = _sel_finite(x, x50, x95)
    _sel_check(x95 > x50)
    span = x95-x50
    ratio = isfinite(span) ? _sel_standardize(x,x50,span) : (x/2-x50/2)/(x95/2-x50/2)
    return _sel_sigmoid(log(19.0)*ratio)
end
"""Raw product of logistic limbs; positive slopes, ascending50<=descending50. No automatic normalization."""
function selectivity_double_logistic(x, ascending50, ascending_slope, descending50, descending_slope)
    x, ascending50, ascending_slope, descending50, descending_slope = _sel_finite(
        x, ascending50, ascending_slope, descending50, descending_slope)
    _sel_check(ascending50 <= descending50 && ascending_slope > 0 && descending_slope > 0)
    return _sel_sigmoid(_sel_scaled_difference(x,ascending50,ascending_slope))*
           _sel_sigmoid(_sel_scaled_difference(descending50,x,descending_slope))
end
"""selectivity_normal(x, peak, sd): exp(-0.5*((x-peak)/sd)^2); positive sd, peak one."""
function selectivity_normal(x, peak, sd)
    x, peak, sd = _sel_finite(x, peak, sd)
    _sel_check(sd > 0)
    z = _sel_standardize(x,peak,sd)
    return exp(-0.5*z*z)
end
"""Two Gaussian limbs joined at a single peak of one; positive widths, no plateau or tail controls."""
function selectivity_double_normal(x, peak, left_sd, right_sd)
    x, peak, left_sd, right_sd = _sel_finite(x, peak, left_sd, right_sd)
    _sel_check(left_sd > 0 && right_sd > 0)
    return selectivity_normal(x,peak,x < peak ? left_sd : right_sd)
end
"""Linear table interpolation; finite ordered knots, nonnegative values; constant/zero/error extrapolation."""
function selectivity_tabulated(x, knots, values, extrapolation="constant")
    x, = _sel_finite(x)
    knots, values = _sel_vector(knots), _sel_vector(values)
    _sel_check(length(knots) >= 2 && length(knots) == length(values))
    _sel_check(all(knots[i] > knots[i-1] for i in 2:length(knots)) && all(v -> v >= 0, values))
    _sel_check(extrapolation isa AbstractString && extrapolation in ("constant","zero","error"))
    if x < first(knots) || x > last(knots)
        _sel_check(extrapolation != "error")
        extrapolation == "zero" && return 0.0
        return x < first(knots) ? first(values) : last(values)
    end
    i = searchsortedlast(knots,x)
    x == knots[i] && return values[i]
    lo, hi = knots[i], knots[i+1]
    span = hi-lo
    fraction = isfinite(span) ? (x-lo)/span : (x/2-lo/2)/(hi/2-lo/2)
    left, right = values[i], values[i+1]
    result = left <= right ? left+fraction*(right-left) : right+(1-fraction)*(left-right)
    return clamp(result,min(left,right),max(left,right))
end
"""Normalize finite nonnegative samples by their positive sampled maximum; empty/all-zero input is invalid."""
function normalize_selectivity(values)
    values = _sel_vector(values)
    _sel_check(all(v -> v >= 0,values))
    peak = maximum(values)
    _sel_check(peak > 0)
    return values ./ peak
end
"""Evaluate a scalar callable in grid order; normalize=true optionally scales the sampled maximum to one."""
function selectivity_on_grid(grid, evaluator; normalize=false)
    grid = _sel_vector(grid)
    _sel_check(normalize isa Bool)
    values = Float64[]
    for x in grid
        _sel_check(applicable(evaluator,x))
        value, = _sel_finite(evaluator(x))
        _sel_check(value >= 0)
        push!(values,value)
    end
    return normalize ? normalize_selectivity(values) : values
end

"""Native age/length selectivity; precise contracts in specs/selectivity.md."""
from bisect import bisect_right
import math
from numbers import Real


def _check(condition):
    if not condition:
        raise ValueError("Input outside the selectivity domain")


def _finite(*args):
    _check(all(isinstance(x, Real) and not isinstance(x, bool) for x in args))
    try:
        result = tuple(float(x) for x in args)
    except (OverflowError, ValueError) as error:
        raise ValueError("Input outside double range") from error
    _check(all(map(math.isfinite, result)))
    return result


def _vector(values):
    try:
        values = list(values)
    except TypeError as error:
        raise ValueError("Expected a nonempty vector") from error
    _check(len(values) > 0)
    return list(_finite(*values))


def _scaled_difference(x, center, scale):
    difference = x-center
    return scale*difference if math.isfinite(difference) else scale*x-scale*center


def _standardize(x, center, width):
    difference = x-center
    return difference/width if math.isfinite(difference) else x/width-center/width


def _sigmoid(z):
    if z >= 0:
        return 1.0/(1.0+math.exp(-z))
    value = math.exp(z)
    return value/(1.0+value)


def selectivity_logistic(x, x50, slope):
    """Ascending logistic, midpoint x50 and positive inverse-coordinate slope."""
    x, x50, slope = _finite(x, x50, slope)
    _check(slope > 0)
    return _sigmoid(_scaled_difference(x, x50, slope))


def selectivity_logistic95(x, x50, x95):
    """Ascending logistic with selectivity 0.5 at x50 and 0.95 at x95>x50."""
    x, x50, x95 = _finite(x, x50, x95)
    _check(x95 > x50)
    span = x95-x50
    ratio = (_standardize(x, x50, span) if math.isfinite(span) else
             (x/2-x50/2)/(x95/2-x50/2))
    return _sigmoid(math.log(19)*ratio)


def selectivity_double_logistic(x, ascending50, ascending_slope, descending50, descending_slope):
    """Product of ascending/descending logistics; positive slopes, ordered midpoints.

    Raw peak is generally below one; component midpoints are not the product's x50s.
    """
    x, ascending50, ascending_slope, descending50, descending_slope = _finite(
        x, ascending50, ascending_slope, descending50, descending_slope)
    _check(ascending50 <= descending50 and ascending_slope > 0 and descending_slope > 0)
    return (_sigmoid(_scaled_difference(x, ascending50, ascending_slope)) *
            _sigmoid(_scaled_difference(descending50, x, descending_slope)))


def selectivity_normal(x, peak, sd):
    """Peak-one Gaussian exp(-0.5*((x-peak)/sd)^2); positive width sd."""
    x, peak, sd = _finite(x, peak, sd)
    _check(sd > 0)
    z = _standardize(x, peak, sd)
    return math.exp(-0.5*z*z)


def selectivity_double_normal(x, peak, left_sd, right_sd):
    """Two Gaussian limbs joined at a single peak of one; positive widths.

    This variant has no plateau or tail-control parameters.
    """
    x, peak, left_sd, right_sd = _finite(x, peak, left_sd, right_sd)
    _check(left_sd > 0 and right_sd > 0)
    return selectivity_normal(x, peak, left_sd if x < peak else right_sd)


def selectivity_tabulated(x, knots, values, extrapolation="constant"):
    """Linear interpolation of nonnegative relative values; constant/zero/error tails.

    Knots must be finite, strictly increasing, and number at least two. Values
    need not be at most one. Exact endpoint queries return their table values.
    """
    x, = _finite(x)
    knots, values = _vector(knots), _vector(values)
    _check(len(knots) >= 2 and len(knots) == len(values))
    _check(all(a < b for a, b in zip(knots, knots[1:])) and all(v >= 0 for v in values))
    _check(isinstance(extrapolation, str) and extrapolation in ("constant", "zero", "error"))
    if x < knots[0] or x > knots[-1]:
        _check(extrapolation != "error")
        if extrapolation == "zero":
            return 0.0
        return values[0] if x < knots[0] else values[-1]
    i = bisect_right(knots, x)-1
    if x == knots[i]:
        return values[i]
    lo, hi = knots[i], knots[i+1]
    span = hi-lo
    fraction = ((x-lo)/span if math.isfinite(span) else
                (x/2-lo/2)/(hi/2-lo/2))
    left, right = values[i], values[i+1]
    result = left+fraction*(right-left) if left <= right else right+(1-fraction)*(left-right)
    return min(max(left, right), max(min(left, right), result))


def normalize_selectivity(values):
    """Divide finite nonnegative sampled values by their positive sampled maximum.

    Empty and all-zero vectors are rejected. No off-grid maximum is inferred.
    """
    values = _vector(values)
    _check(all(v >= 0 for v in values))
    maximum = max(values)
    _check(maximum > 0)
    return [v/maximum for v in values]


def selectivity_on_grid(grid, evaluator, normalize=False):
    """Evaluate a scalar callable in supplied grid order; optionally normalize samples."""
    grid = _vector(grid)
    _check(callable(evaluator) and isinstance(normalize, bool))
    values = list(_finite(*(evaluator(x) for x in grid)))
    _check(all(v >= 0 for v in values))
    return normalize_selectivity(values) if normalize else values


__all__ = ["selectivity_logistic", "selectivity_logistic95", "selectivity_double_logistic",
           "selectivity_normal", "selectivity_double_normal", "selectivity_tabulated",
           "normalize_selectivity", "selectivity_on_grid"]

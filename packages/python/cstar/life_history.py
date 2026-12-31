"""Life-history models. Equations and units: specs/life_history.md.

Public scalar arguments are finite real numbers unless a distribution bound
explicitly permits infinity. Results outside float range raise ValueError.
"""
import math
from numbers import Real
from .growth import von_bertalanffy


def _finite(*args):
    if any(isinstance(x, bool) or not isinstance(x, Real) for x in args):
        raise ValueError("Expected finite real scalars")
    try:
        values = tuple(float(x) for x in args)
    except (OverflowError, ValueError) as error:
        raise ValueError("Input is outside float range") from error
    if not all(map(math.isfinite, values)):
        raise ValueError("Expected finite real scalars")
    return values


def _require(condition):
    if not condition:
        raise ValueError("Input outside the documented domain")


def _exp(x):
    try:
        value = math.exp(x)
    except OverflowError as error:
        raise ValueError("Result is outside float range") from error
    _require(math.isfinite(value))
    return value


def _result(x):
    _require(math.isfinite(x))
    return x


def _scaled_difference(x, y, scale):
    difference = x-y
    return scale*difference if math.isfinite(difference) else scale*x-scale*y


def _standardize(x, mean, sd):
    difference = x-mean
    if math.isfinite(x) and not math.isfinite(difference):
        return x/sd-mean/sd
    return difference/sd


def _sigmoid(x):
    if x >= 0:
        return 1.0 / (1.0 + math.exp(-x))
    z = math.exp(x)
    return z / (1.0 + z)


def von_bertalanffy_update(linf, k, length, dt):
    """Length after dt; 0 <= length <= linf, k and dt nonnegative."""
    linf, k, length, dt = _finite(linf, k, length, dt)
    _require(linf > 0 and k >= 0 and 0 <= length <= linf and dt >= 0)
    return length + (linf - length) * -math.expm1(-k * dt)


def von_bertalanffy_age(linf, k, t0, length):
    """Inverse growth; k > 0 and 0 <= length < linf."""
    linf, k, t0, length = _finite(linf, k, t0, length)
    _require(linf > 0 and k > 0 and 0 <= length < linf)
    return _result(t0 - math.log1p(-length / linf) / k)


def von_bertalanffy_rate(linf, k, t0, age):
    """Instantaneous length growth rate on the original growth domain."""
    von_bertalanffy(linf, k, t0, age)  # Validate the same domain.
    linf, k, t0, age = _finite(linf, k, t0, age)
    if k == 0:
        return 0.0
    return _exp(math.log(linf) + math.log(k) - _scaled_difference(age, t0, k))


def gompertz_growth(linf, k, ti, age):
    """Linf exp(-exp(-k(age-ti))); ti is the inflection age."""
    linf, k, ti, age = _finite(linf, k, ti, age)
    _require(linf > 0 and k >= 0)
    z = 0.0 if k == 0 else -_scaled_difference(age, ti, k)
    if z > 709:
        return 0.0
    return linf * math.exp(-math.exp(z))


def logistic_growth(linf, k, ti, age):
    """Linf / (1 + exp(-k(age-ti))); k >= 0."""
    linf, k, ti, age = _finite(linf, k, ti, age)
    _require(linf > 0 and k >= 0)
    return linf * _sigmoid(0.0 if k == 0 else _scaled_difference(age, ti, k))


def richards_growth(linf, k, ti, shape, age):
    """Generalized logistic: Linf (1 + shape exp(-k(age-ti)))^(-1/shape)."""
    linf, k, ti, shape, age = _finite(linf, k, ti, shape, age)
    _require(linf > 0 and k >= 0 and shape > 0)
    z = math.log(shape) + (0.0 if k == 0 else -_scaled_difference(age, ti, k))
    if z < -36:
        return gompertz_growth(linf, k, ti, age)
    softplus = max(z, 0.0) + math.log1p(math.exp(-abs(z)))
    return linf * math.exp(-softplus / shape)


def schnute_growth(y1, y2, t1, t2, a, b, age):
    """Schnute interpolation, including a=0 and b=0 limits; t1 <= age <= t2."""
    y1, y2, t1, t2, a, b, age = _finite(y1, y2, t1, t2, a, b, age)
    _require(0 < y1 <= y2 and t1 < t2 and t1 <= age <= t2 and a >= 0)
    span = _result(t2 - t1)
    if age == t1 or y1 == y2:
        return y1
    if age == t2:
        return y2
    f = (age-t1) / span if a == 0 or a*span == 0 else -math.expm1(-a*(age-t1)) / -math.expm1(-a*span)
    if f == 0:
        return y1
    if f == 1:
        return y2
    delta = _result(b * (math.log(y2) - math.log(y1)))
    if b == 0:
        log_y = (1-f)*math.log(y1) + f*math.log(y2)
    elif abs(delta) < 1e-8:
        log_ratio = math.log(y2)-math.log(y1)
        log_y = math.log(y1) + f*log_ratio + 0.5*f*(1-f)*delta*log_ratio
    elif abs(delta) < 0.5:
        log_y = math.log(y1) + math.log1p(f * math.expm1(delta)) / b
    else:
        u, v = math.log1p(-f), math.log(f) + delta
        m = max(u, v)
        log_y = math.log(y1) + (m + math.log(math.exp(u-m)+math.exp(v-m))) / b
    return min(y2, max(y1, _exp(log_y)))


def length_weight(length, coefficient, exponent):
    """Weight = coefficient * length^exponent; positive coefficient/exponent."""
    length, coefficient, exponent = _finite(length, coefficient, exponent)
    _require(length >= 0 and coefficient > 0 and exponent > 0)
    return 0.0 if length == 0 else _exp(math.log(coefficient) + exponent*math.log(length))


def weight_length(weight, coefficient, exponent):
    """Inverse of length_weight with matching units."""
    weight, coefficient, exponent = _finite(weight, coefficient, exponent)
    _require(weight >= 0 and coefficient > 0 and exponent > 0)
    return 0.0 if weight == 0 else _exp((math.log(weight)-math.log(coefficient))/exponent)


def allometric_fecundity(size, coefficient, exponent):
    """Egg count = coefficient * size^exponent; size units are explicit."""
    return length_weight(size, coefficient, exponent)


def maturity_logistic(x, x50, slope):
    """Mature fraction; x can be age or length, slope > 0."""
    x, x50, slope = _finite(x, x50, slope)
    _require(slope > 0)
    return _sigmoid(_scaled_difference(x, x50, slope))


def maturity_logistic95(x, x50, x95):
    """Mature fractions 0.5 at x50 and 0.95 at x95 > x50."""
    x, x50, x95 = _finite(x, x50, x95)
    _require(x95 > x50)
    span = _result(x95-x50)
    return _sigmoid(math.log(19) * _standardize(x, x50, span))


def maturity_knife_edge(x, threshold):
    """Mature fraction equals one at and above threshold, zero below."""
    x, threshold = _finite(x, threshold)
    return float(x >= threshold)


def mortality_then_tmax(tmax):
    """Then et al. longevity estimator; tmax in years, output per year."""
    tmax, = _finite(tmax)
    _require(tmax > 0)
    return _exp(math.log(4.899) - 0.916*math.log(tmax))


def mortality_then_growth(k, linf_cm):
    """Then et al. growth estimator; k/year, Linf in cm, output per year."""
    k, linf_cm = _finite(k, linf_cm)
    _require(k > 0 and linf_cm > 0)
    return _exp(math.log(4.118) + 0.73*math.log(k) - 0.33*math.log(linf_cm))


def survival(mortality, dt):
    """Exp(-mortality * dt); both arguments nonnegative."""
    mortality, dt = _finite(mortality, dt)
    _require(mortality >= 0 and dt >= 0)
    return math.exp(-mortality*dt)


def mortality_from_survival(probability, dt):
    """Instantaneous mortality; 0 < probability <= 1 and dt > 0."""
    probability, dt = _finite(probability, dt)
    _require(0 < probability <= 1 and dt > 0)
    return _result(-math.log(probability)/dt)


def longevity_from_mortality(mortality, remaining):
    """Time until a specified surviving fraction, not an empirical maximum age."""
    mortality, remaining = _finite(mortality, remaining)
    _require(mortality > 0 and 0 < remaining < 1)
    return _result(-math.log(remaining)/mortality)


def _bounds(lower, upper):
    _require(all(isinstance(x, Real) and not isinstance(x, bool) for x in (lower, upper)))
    lower, upper = float(lower), float(upper)
    _require(not math.isnan(lower) and not math.isnan(upper) and lower < upper)
    return lower, upper


def _normal_interval(lo, hi):
    q = lambda z: 0.5*math.erfc(z/math.sqrt(2))
    if lo >= 0:
        return max(0.0, q(lo)-q(hi))
    if hi <= 0:
        return max(0.0, q(-hi)-q(-lo))
    return max(0.0, 1.0-q(-lo)-q(hi))


def normal_length_probability(lower, upper, mean, sd):
    """Untruncated normal probability in (lower, upper]; bounds may be infinite."""
    mean, sd = _finite(mean, sd)
    lower, upper = _bounds(lower, upper)
    _require(mean >= 0 and sd > 0)
    return _normal_interval(_standardize(lower, mean, sd), _standardize(upper, mean, sd))


def lognormal_length_probability(lower, upper, mean, cv):
    """Lognormal bin probability, parameterized by arithmetic mean and CV."""
    mean, cv = _finite(mean, cv)
    lower, upper = _bounds(lower, upper)
    _require(lower >= 0 and mean > 0 and cv > 0)
    variance = math.log1p(cv*cv) if cv <= 1 else 2*math.log(cv) + math.log1p((1/cv)**2)
    sdlog = math.sqrt(variance)
    _require(sdlog > 0)  # Extremely small CV may underflow in double precision.
    mu = math.log(mean)-variance/2
    lo = -math.inf if lower == 0 else (math.log(lower)-mu)/sdlog
    hi = (math.log(upper)-mu)/sdlog
    return _normal_interval(lo, hi)


def age_length_key(means, spreads, edges, distribution="normal"):
    """Rows=ages, columns=bins. Spreads are SDs (normal) or CVs (lognormal).

    Partial edge ranges intentionally omit tail mass; no renormalization occurs.
    """
    means, spreads, edges = list(means), list(spreads), list(edges)
    _require(len(means) > 0 and len(means) == len(spreads) and len(edges) >= 2)
    functions = {"normal": normal_length_probability, "lognormal": lognormal_length_probability}
    _require(distribution in functions)
    fn = functions[distribution]
    return [[fn(lo, hi, mean, spread) for lo, hi in zip(edges, edges[1:])]
            for mean, spread in zip(means, spreads)]


__all__ = ["von_bertalanffy_update", "von_bertalanffy_age", "von_bertalanffy_rate",
           "gompertz_growth", "logistic_growth", "richards_growth", "schnute_growth",
           "length_weight", "weight_length", "allometric_fecundity", "maturity_logistic",
           "maturity_logistic95", "maturity_knife_edge", "mortality_then_tmax",
           "mortality_then_growth", "survival", "mortality_from_survival",
           "longevity_from_mortality", "normal_length_probability",
           "lognormal_length_probability", "age_length_key"]

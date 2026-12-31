# Native life-history models. See specs/life_history.md.
function _finite(values...)
    all(x -> x isa Real && !(x isa Bool), values) || throw(ArgumentError("Expected real scalars"))
    converted = Float64.(values)
    all(isfinite, converted) || throw(ArgumentError("Expected finite real scalars"))
    return converted
end
_require(condition) = condition || throw(ArgumentError("Input or result outside the documented domain"))
_result(x) = (_require(isfinite(x)); x)
_exp(x) = _result(exp(x))
function _scaled_difference(x, y, scale)
    difference = x-y
    return isfinite(difference) ? scale*difference : scale*x-scale*y
end
function _standardize(x, mean, sd)
    difference = x-mean
    isfinite(x) && !isfinite(difference) && return x/sd-mean/sd
    return difference/sd
end
function _sigmoid(x)
    x >= 0 && return 1 / (1 + exp(-x))
    z = exp(x)
    return z / (1 + z)
end
# Julia ships its libm with the runtime. No CSTAR C/C++ library is involved.
_erfc(x::Float64) = ccall((:erfc, Base.Math.libm), Float64, (Float64,), x)
function _bounds(lower, upper)
    _require(all(x -> x isa Real && !(x isa Bool), (lower, upper)))
    lower, upper = Float64(lower), Float64(upper)
    _require(!isnan(lower) && !isnan(upper) && lower < upper)
    return lower, upper
end
function _normal_interval(lo, hi)
    q(z) = 0.5 * _erfc(z / sqrt(2.0))
    lo >= 0 && return max(0.0, q(lo) - q(hi))
    hi <= 0 && return max(0.0, q(-hi) - q(-lo))
    return max(0.0, 1 - q(-lo) - q(hi))
end

function von_bertalanffy_update(linf, k, length, dt)
    linf, k, length, dt = _finite(linf, k, length, dt)
    _require(linf > 0 && k >= 0 && 0 <= length <= linf && dt >= 0)
    return length + (linf - length) * -expm1(-k * dt)
end
function von_bertalanffy_age(linf, k, t0, length)
    linf, k, t0, length = _finite(linf, k, t0, length)
    _require(linf > 0 && k > 0 && 0 <= length < linf)
    return _result(t0 - log1p(-length / linf) / k)
end
function von_bertalanffy_rate(linf, k, t0, age)
    linf, k, t0, age = _finite(linf, k, t0, age)
    von_bertalanffy(linf, k, t0, age)
    k == 0 && return 0.0
    return _exp(log(linf) + log(k) - _scaled_difference(age, t0, k))
end
function gompertz_growth(linf, k, ti, age)
    linf, k, ti, age = _finite(linf, k, ti, age)
    _require(linf > 0 && k >= 0)
    z = k == 0 ? 0.0 : -_scaled_difference(age, ti, k)
    z > 709 && return 0.0
    return linf * exp(-exp(z))
end
function logistic_growth(linf, k, ti, age)
    linf, k, ti, age = _finite(linf, k, ti, age)
    _require(linf > 0 && k >= 0)
    return linf * _sigmoid(k == 0 ? 0.0 : _scaled_difference(age, ti, k))
end
function richards_growth(linf, k, ti, shape, age)
    linf, k, ti, shape, age = _finite(linf, k, ti, shape, age)
    _require(linf > 0 && k >= 0 && shape > 0)
    z = log(shape) + (k == 0 ? 0.0 : -_scaled_difference(age, ti, k))
    z < -36 && return gompertz_growth(linf,k,ti,age)
    softplus = max(z, 0.0) + log1p(exp(-abs(z)))
    return linf * exp(-softplus / shape)
end
function schnute_growth(y1, y2, t1, t2, a, b, age)
    y1, y2, t1, t2, a, b, age = _finite(y1, y2, t1, t2, a, b, age)
    _require(0 < y1 <= y2 && t1 < t2 && t1 <= age <= t2 && a >= 0)
    span = _result(t2 - t1)
    (age == t1 || y1 == y2) && return y1
    age == t2 && return y2
    f = (a == 0 || a * span == 0) ? (age-t1)/span : -expm1(-a*(age-t1)) / -expm1(-a*span)
    f == 0 && return y1
    f == 1 && return y2
    delta = _result(b * (log(y2) - log(y1)))
    if b == 0
        log_y = (1-f)*log(y1) + f*log(y2)
    elseif abs(delta) < 1e-8
        log_ratio = log(y2)-log(y1)
        log_y = log(y1)+f*log_ratio+0.5*f*(1-f)*delta*log_ratio
    elseif abs(delta) < 0.5
        log_y = log(y1) + log1p(f * expm1(delta)) / b
    else
        u, v = log1p(-f), log(f) + delta
        m = max(u, v)
        log_y = log(y1) + (m + log(exp(u-m)+exp(v-m))) / b
    end
    return min(y2, max(y1, _exp(log_y)))
end
function length_weight(length, coefficient, exponent)
    length, coefficient, exponent = _finite(length, coefficient, exponent)
    _require(length >= 0 && coefficient > 0 && exponent > 0)
    return length == 0 ? 0.0 : _exp(log(coefficient) + exponent*log(length))
end
function weight_length(weight, coefficient, exponent)
    weight, coefficient, exponent = _finite(weight, coefficient, exponent)
    _require(weight >= 0 && coefficient > 0 && exponent > 0)
    return weight == 0 ? 0.0 : _exp((log(weight)-log(coefficient))/exponent)
end
allometric_fecundity(size, coefficient, exponent) = length_weight(size, coefficient, exponent)
function maturity_logistic(x, x50, slope)
    x, x50, slope = _finite(x, x50, slope)
    _require(slope > 0)
    return _sigmoid(_scaled_difference(x, x50, slope))
end
function maturity_logistic95(x, x50, x95)
    x, x50, x95 = _finite(x, x50, x95)
    _require(x95 > x50)
    span = _result(x95-x50)
    return _sigmoid(log(19.0) * _standardize(x, x50, span))
end
function maturity_knife_edge(x, threshold)
    x, threshold = _finite(x, threshold)
    return Float64(x >= threshold)
end
function mortality_then_tmax(tmax)
    tmax, = _finite(tmax)
    _require(tmax > 0)
    return _exp(log(4.899) - 0.916*log(tmax))
end
function mortality_then_growth(k, linf_cm)
    k, linf_cm = _finite(k, linf_cm)
    _require(k > 0 && linf_cm > 0)
    return _exp(log(4.118) + 0.73*log(k) - 0.33*log(linf_cm))
end
function survival(mortality, dt)
    mortality, dt = _finite(mortality, dt)
    _require(mortality >= 0 && dt >= 0)
    return exp(-mortality*dt)
end
function mortality_from_survival(probability, dt)
    probability, dt = _finite(probability, dt)
    _require(0 < probability <= 1 && dt > 0)
    return _result(-log(probability)/dt)
end
function longevity_from_mortality(mortality, remaining)
    mortality, remaining = _finite(mortality, remaining)
    _require(mortality > 0 && 0 < remaining < 1)
    return _result(-log(remaining)/mortality)
end
function normal_length_probability(lower, upper, mean, sd)
    mean, sd = _finite(mean, sd)
    lower, upper = _bounds(lower, upper)
    _require(mean >= 0 && sd > 0)
    return _normal_interval(_standardize(lower, mean, sd), _standardize(upper, mean, sd))
end
function lognormal_length_probability(lower, upper, mean, cv)
    mean, cv = _finite(mean, cv)
    lower, upper = _bounds(lower, upper)
    _require(lower >= 0 && mean > 0 && cv > 0)
    variance = cv <= 1 ? log1p(cv*cv) : 2*log(cv) + log1p((1/cv)^2)
    sdlog = sqrt(variance)
    _require(sdlog > 0)
    mu = log(mean)-variance/2
    lo = lower == 0 ? -Inf : (log(lower)-mu)/sdlog
    return _normal_interval(lo, (log(upper)-mu)/sdlog)
end
function age_length_key(means::AbstractVector, spreads::AbstractVector, edges::AbstractVector,
                        distribution::AbstractString="normal")
    _require(!isempty(means) && length(means) == length(spreads) && length(edges) >= 2)
    _require(distribution in ("normal", "lognormal"))
    fn = distribution == "normal" ? normal_length_probability : lognormal_length_probability
    return [fn(edges[j], edges[j+1], means[i], spreads[i]) for i in eachindex(means), j in 1:(length(edges)-1)]
end

@doc "von_bertalanffy_update(linf, k, length, dt)\n\nLength after dt; 0 <= length <= linf, k and dt nonnegative. See specs/life_history.md for the complete domain and units." von_bertalanffy_update
@doc "von_bertalanffy_age(linf, k, t0, length)\n\nInverse growth; k > 0 and 0 <= length < linf. See specs/life_history.md for the complete domain and units." von_bertalanffy_age
@doc "von_bertalanffy_rate(linf, k, t0, age)\n\nInstantaneous length growth rate on the original growth domain. See specs/life_history.md for the complete domain and units." von_bertalanffy_rate
@doc "gompertz_growth(linf, k, ti, age)\n\nLinf exp(-exp(-k(age-ti))); ti is the inflection age. See specs/life_history.md for the complete domain and units." gompertz_growth
@doc "logistic_growth(linf, k, ti, age)\n\nLinf / (1 + exp(-k(age-ti))); k >= 0. See specs/life_history.md for the complete domain and units." logistic_growth
@doc "richards_growth(linf, k, ti, shape, age)\n\nGeneralized logistic: Linf (1 + shape exp(-k(age-ti)))^(-1/shape). See specs/life_history.md for the complete domain and units." richards_growth
@doc "schnute_growth(y1, y2, t1, t2, a, b, age)\n\nSchnute interpolation, including a=0 and b=0 limits; t1 <= age <= t2. See specs/life_history.md for the complete domain and units." schnute_growth
@doc "length_weight(length, coefficient, exponent)\n\nWeight = coefficient * length^exponent; positive coefficient/exponent. See specs/life_history.md for the complete domain and units." length_weight
@doc "weight_length(weight, coefficient, exponent)\n\nInverse of length_weight with matching units. See specs/life_history.md for the complete domain and units." weight_length
@doc "allometric_fecundity(size, coefficient, exponent)\n\nEgg count = coefficient * size^exponent; size units are explicit. See specs/life_history.md for the complete domain and units." allometric_fecundity
@doc "maturity_logistic(x, x50, slope)\n\nMature fraction; x can be age or length, slope > 0. See specs/life_history.md for the complete domain and units." maturity_logistic
@doc "maturity_logistic95(x, x50, x95)\n\nMature fractions 0.5 at x50 and 0.95 at x95 > x50. See specs/life_history.md for the complete domain and units." maturity_logistic95
@doc "maturity_knife_edge(x, threshold)\n\nMature fraction equals one at and above threshold, zero below. See specs/life_history.md for the complete domain and units." maturity_knife_edge
@doc "mortality_then_tmax(tmax)\n\nThen et al. longevity estimator; tmax in years, output per year. See specs/life_history.md for the complete domain and units." mortality_then_tmax
@doc "mortality_then_growth(k, linf_cm)\n\nThen et al. growth estimator; k/year, Linf in cm, output per year. See specs/life_history.md for the complete domain and units." mortality_then_growth
@doc "survival(mortality, dt)\n\nExp(-mortality * dt); both arguments nonnegative. See specs/life_history.md for the complete domain and units." survival
@doc "mortality_from_survival(probability, dt)\n\nInstantaneous mortality; 0 < probability <= 1 and dt > 0. See specs/life_history.md for the complete domain and units." mortality_from_survival
@doc "longevity_from_mortality(mortality, remaining)\n\nTime until a specified surviving fraction, not an empirical maximum age. See specs/life_history.md for the complete domain and units." longevity_from_mortality
@doc "normal_length_probability(lower, upper, mean, sd)\n\nUntruncated normal probability in (lower, upper]; bounds may be infinite. See specs/life_history.md for the complete domain and units." normal_length_probability
@doc "lognormal_length_probability(lower, upper, mean, cv)\n\nLognormal bin probability, parameterized by arithmetic mean and CV. See specs/life_history.md for the complete domain and units." lognormal_length_probability
@doc "age_length_key(means, spreads, edges, distribution)\n\nRows=ages, columns=bins. Spreads are SDs (normal) or CVs (lognormal).

Partial edge ranges intentionally omit tail mass; no renormalization occurs. See specs/life_history.md for the complete domain and units." age_length_key

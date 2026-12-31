# Native deterministic recruitment; see specs/recruitment.md.
function _sr_inputs(values...)
    all(x -> x isa Real && !(x isa Bool), values) || throw(ArgumentError("Expected real scalars"))
    converted = Float64.(values)
    all(isfinite, converted) || throw(ArgumentError("Expected finite real scalars"))
    return converted
end
_sr_check(condition) = condition || throw(ArgumentError("Input or result outside the recruitment model domain"))
_sr_exp(x) = (value = exp(x); _sr_check(isfinite(value)); value)
_sr_softplus(x) = max(x, 0.0) + log1p(exp(-abs(x)))
_sr_logadd(x, y) = max(x, y) + log1p(exp(-abs(x-y)))
function _sr_s0(r0, phi0)
    _sr_check(r0 > 0 && phi0 > 0)
    value = r0*phi0
    _sr_check(isfinite(value) && value > 0)
    return value
end

"""constant_recruitment(r0): stock-independent recruitment; r0 >= 0."""
function constant_recruitment(r0)
    r0, = _sr_inputs(r0)
    _sr_check(r0 >= 0)
    return r0
end
"""beverton_holt(alpha, beta, spawning): alpha*S/(beta+S); alpha is maximum recruitment, beta is S50."""
function beverton_holt(alpha, beta, spawning)
    alpha, beta, spawning = _sr_inputs(alpha, beta, spawning)
    _sr_check(alpha > 0 && beta > 0 && spawning >= 0)
    spawning == 0 && return 0.0
    return _sr_exp(log(alpha)-_sr_softplus(log(beta)-log(spawning)))
end
"""beverton_holt_steepness(r0, phi0, h, spawning): equilibrium form; 0.2 <= h < 1, S0=r0*phi0."""
function beverton_holt_steepness(r0, phi0, h, spawning)
    r0, phi0, h, spawning = _sr_inputs(r0, phi0, h, spawning)
    s0 = _sr_s0(r0, phi0)
    _sr_check(0.2 <= h < 1 && spawning >= 0)
    spawning == 0 && return 0.0
    h == 0.2 && return _sr_exp(log(spawning)-log(phi0))
    denominator = _sr_logadd(log1p(-h)+log(s0),log(5*(h-0.2))+log(spawning))
    return _sr_exp(log(r0)+log(4*h)+log(spawning)-denominator)
end
"""ricker(alpha, beta, spawning): alpha*S*exp(-beta*S); alpha > 0, beta >= 0."""
function ricker(alpha, beta, spawning)
    alpha, beta, spawning = _sr_inputs(alpha, beta, spawning)
    _sr_check(alpha > 0 && beta >= 0 && spawning >= 0)
    spawning == 0 && return 0.0
    return _sr_exp(log(alpha)+log(spawning)-beta*spawning)
end
"""ricker_equilibrium(r0, phi0, productivity, spawning): (S/phi0)*exp(A*(1-S/S0)); productivity=A>=0."""
function ricker_equilibrium(r0, phi0, productivity, spawning)
    r0, phi0, productivity, spawning = _sr_inputs(r0, phi0, productivity, spawning)
    s0 = _sr_s0(r0, phi0)
    _sr_check(productivity >= 0 && spawning >= 0)
    spawning == 0 && return 0.0
    adjustment = 0.0
    if productivity != 0
        depletion_difference = (spawning-s0)/s0
        if isfinite(depletion_difference)
            adjustment = -productivity*depletion_difference
        else
            log_density = log(productivity)+log(spawning)-log(s0)
            density = log_density <= 709 ? exp(log_density) : Inf
            adjustment = productivity-density
        end
    end
    return _sr_exp(log(spawning)-log(phi0)+adjustment)
end
"""ricker_steepness(r0, phi0, h, spawning): A=log(5*h)/0.8; h>=0.2 may exceed one."""
function ricker_steepness(r0, phi0, h, spawning)
    r0, phi0, h, spawning = _sr_inputs(r0, phi0, h, spawning)
    _sr_check(h >= 0.2)
    log_ratio = h < 1 ? log1p((h-0.2)/0.2) : log(h)+log(5.0)
    return ricker_equilibrium(r0,phi0,log_ratio/0.8,spawning)
end
"""beverton_holt_dep(alpha, beta, exponent, spawning): alpha*S^c/(beta+S^c); c>=1; beta has stock^c units."""
function beverton_holt_dep(alpha, beta, exponent, spawning)
    alpha, beta, exponent, spawning = _sr_inputs(alpha, beta, exponent, spawning)
    _sr_check(alpha > 0 && beta > 0 && exponent >= 1 && spawning >= 0)
    spawning == 0 && return 0.0
    return _sr_exp(log(alpha)-_sr_softplus(log(beta)-exponent*log(spawning)))
end
"""shepherd(alpha, beta, exponent, spawning): alpha*S/(1+(S/beta)^c); alpha,beta,c>0."""
function shepherd(alpha, beta, exponent, spawning)
    alpha, beta, exponent, spawning = _sr_inputs(alpha, beta, exponent, spawning)
    _sr_check(alpha > 0 && beta > 0 && exponent > 0 && spawning >= 0)
    spawning == 0 && return 0.0
    penalty = _sr_softplus(exponent*(log(spawning)-log(beta)))
    return _sr_exp(log(alpha)+log(spawning)-penalty)
end
"""deriso(alpha, beta, shape, spawning): alpha*S*(1-beta*c*S)^(1/c); c=0 gives Ricker. For c>0 require beta*c*S<=1."""
function deriso(alpha, beta, shape, spawning)
    alpha, beta, shape, spawning = _sr_inputs(alpha, beta, shape, spawning)
    _sr_check(alpha > 0 && beta >= 0 && spawning >= 0)
    shape == 0 && return ricker(alpha,beta,spawning)
    spawning == 0 && return 0.0
    beta == 0 && return _sr_exp(log(alpha)+log(spawning))
    density = beta*spawning
    log_u = log(abs(shape))+log(beta)+log(spawning)
    if log_u < -18
        t = copysign(exp(log_u),shape)
        adjustment = -density*(1+t/2+t*t/3)
    elseif shape > 0
        t = shape*density
        if !(isfinite(t) && t > 0)
            t = log_u <= 709 ? exp(log_u) : Inf
        end
        _sr_check(t <= 1)
        t == 1 && return 0.0
        adjustment = log1p(-t)/shape
    else
        adjustment = -_sr_softplus(log_u)/abs(shape)
    end
    return _sr_exp(log(alpha)+log(spawning)+adjustment)
end

"""Deterministic stock–recruitment models; see specs/recruitment.md.

All scalar inputs must be finite. Spawning stock is nonnegative. Scalar
outputs are nonnegative doubles; unrepresentable result overflow is rejected.
No recruitment deviations or bias adjustments are applied.
"""
import math
from numbers import Real


def _inputs(*args):
    if any(isinstance(x, bool) or not isinstance(x, Real) for x in args):
        raise ValueError("Expected finite real scalars")
    try:
        values = tuple(float(x) for x in args)
    except (OverflowError, ValueError) as error:
        raise ValueError("Input outside double range") from error
    _check(all(map(math.isfinite, values)))
    return values


def _check(condition):
    if not condition:
        raise ValueError("Input or result outside the recruitment model domain")


def _exp(log_value):
    try:
        result = math.exp(log_value)
    except OverflowError as error:
        raise ValueError("Recruitment exceeds double range") from error
    _check(math.isfinite(result))
    return result


def _softplus(x):
    return max(x, 0.0) + math.log1p(math.exp(-abs(x)))


def _logadd(x, y):
    m = max(x, y)
    return m + math.log1p(math.exp(-abs(x-y)))


def _s0(r0, phi0):
    _check(r0 > 0 and phi0 > 0)
    value = r0*phi0
    _check(math.isfinite(value) and value > 0)
    return value


def constant_recruitment(r0):
    """Stock-independent recruitment; r0 >= 0, including zero."""
    r0, = _inputs(r0)
    _check(r0 >= 0)
    return r0


def beverton_holt(alpha, beta, spawning):
    """alpha*S/(beta+S); alpha is maximum recruitment and beta is S50."""
    alpha, beta, spawning = _inputs(alpha, beta, spawning)
    _check(alpha > 0 and beta > 0 and spawning >= 0)
    if spawning == 0:
        return 0.0
    return _exp(math.log(alpha)-_softplus(math.log(beta)-math.log(spawning)))


def beverton_holt_steepness(r0, phi0, h, spawning):
    """Equilibrium/steepness Beverton–Holt; 0.2 <= h < 1, S0=r0*phi0."""
    r0, phi0, h, spawning = _inputs(r0, phi0, h, spawning)
    s0 = _s0(r0, phi0)
    _check(0.2 <= h < 1 and spawning >= 0)
    if spawning == 0:
        return 0.0
    if h == 0.2:
        return _exp(math.log(spawning)-math.log(phi0))
    denominator = _logadd(math.log1p(-h)+math.log(s0),
                          math.log(5*(h-0.2))+math.log(spawning))
    return _exp(math.log(r0)+math.log(4*h)+math.log(spawning)-denominator)


def ricker(alpha, beta, spawning):
    """alpha*S*exp(-beta*S); alpha > 0, beta >= 0."""
    alpha, beta, spawning = _inputs(alpha, beta, spawning)
    _check(alpha > 0 and beta >= 0 and spawning >= 0)
    if spawning == 0:
        return 0.0
    return _exp(math.log(alpha)+math.log(spawning)-beta*spawning)


def ricker_equilibrium(r0, phi0, productivity, spawning):
    """(S/phi0)*exp(A*(1-S/S0)); productivity is nonnegative dimensionless A."""
    r0, phi0, productivity, spawning = _inputs(r0, phi0, productivity, spawning)
    s0 = _s0(r0, phi0)
    _check(productivity >= 0 and spawning >= 0)
    if spawning == 0:
        return 0.0
    if productivity == 0:
        adjustment = 0.0
    else:
        depletion_difference = (spawning-s0)/s0
        if math.isfinite(depletion_difference):
            adjustment = -productivity*depletion_difference
        else:
            log_density = math.log(productivity)+math.log(spawning)-math.log(s0)
            density = math.exp(log_density) if log_density <= 709 else math.inf
            adjustment = productivity-density
    return _exp(math.log(spawning)-math.log(phi0)+adjustment)


def ricker_steepness(r0, phi0, h, spawning):
    """Ricker with A=log(5*h)/0.8; h >= 0.2 may exceed one."""
    r0, phi0, h, spawning = _inputs(r0, phi0, h, spawning)
    _check(h >= 0.2)
    log_ratio = math.log1p((h-0.2)/0.2) if h < 1 else math.log(h)+math.log(5)
    return ricker_equilibrium(r0, phi0, log_ratio/0.8, spawning)


def beverton_holt_dep(alpha, beta, exponent, spawning):
    """alpha*S^c/(beta+S^c); c>=1, beta has stock^c units (S50^c)."""
    alpha, beta, exponent, spawning = _inputs(alpha, beta, exponent, spawning)
    _check(alpha > 0 and beta > 0 and exponent >= 1 and spawning >= 0)
    if spawning == 0:
        return 0.0
    return _exp(math.log(alpha)-_softplus(math.log(beta)-exponent*math.log(spawning)))


def shepherd(alpha, beta, exponent, spawning):
    """alpha*S/(1+(S/beta)^c); alpha,beta,c > 0."""
    alpha, beta, exponent, spawning = _inputs(alpha, beta, exponent, spawning)
    _check(alpha > 0 and beta > 0 and exponent > 0 and spawning >= 0)
    if spawning == 0:
        return 0.0
    penalty = _softplus(exponent*(math.log(spawning)-math.log(beta)))
    return _exp(math.log(alpha)+math.log(spawning)-penalty)


def deriso(alpha, beta, shape, spawning):
    """alpha*S*(1-beta*c*S)^(1/c), including c=0 Ricker limit.

    alpha>0, beta>=0. For positive c require beta*c*S<=1; equality gives zero.
    """
    alpha, beta, shape, spawning = _inputs(alpha, beta, shape, spawning)
    _check(alpha > 0 and beta >= 0 and spawning >= 0)
    if shape == 0:
        return ricker(alpha, beta, spawning)
    if spawning == 0:
        return 0.0
    if beta == 0:
        return _exp(math.log(alpha)+math.log(spawning))
    density = beta*spawning
    log_u = math.log(abs(shape))+math.log(beta)+math.log(spawning)
    if log_u < -18:
        # The series remains stable even when shape*density underflows.
        t = math.copysign(math.exp(log_u), shape)
        adjustment = -density*(1+t/2+t*t/3)
    elif shape > 0:
        t = shape*density
        if not (math.isfinite(t) and t > 0):
            t = math.exp(log_u) if log_u <= 709 else math.inf
        _check(t <= 1)
        if t == 1:
            return 0.0
        adjustment = math.log1p(-t)/shape
    else:
        adjustment = -_softplus(log_u)/abs(shape)
    return _exp(math.log(alpha)+math.log(spawning)+adjustment)


__all__ = ["constant_recruitment", "beverton_holt", "beverton_holt_steepness",
           "ricker", "ricker_equilibrium", "ricker_steepness", "beverton_holt_dep",
           "shepherd", "deriso"]

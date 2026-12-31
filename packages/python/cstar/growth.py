"""Growth models with explicit scalar parameter contracts."""
import math
from numbers import Real


def von_bertalanffy(linf, k, t0, age):
    """Return length at age; require linf > 0, k >= 0, age >= t0."""
    values = (linf, k, t0, age)
    if any(isinstance(x, bool) or not isinstance(x, Real) for x in values):
        raise ValueError("Expected finite real scalars")
    linf, k, t0, age = map(float, values)
    if not all(map(math.isfinite, (linf, k, t0, age))) or linf <= 0 or k < 0 or age < t0:
        raise ValueError("Expected finite inputs, linf > 0, k >= 0 and age >= t0")
    if k == 0:
        return 0.0
    difference = age - t0
    elapsed = k*difference if math.isfinite(difference) else k*age-k*t0
    return linf * -math.expm1(-elapsed)

# growth.von_bertalanffy — specification 0.2.0

Length at age: `L(age) = linf * (1 - exp(-k * (age - t0)))`.

Parameters: `linf` is positive asymptotic length; `k` is a nonnegative growth rate; `t0` is age at zero length; `age` is evaluation age. All inputs must be finite real scalars. Require `age >= t0` for this initial public contract. Zero growth and age equal to t0 yield zero length. Output has the same length units as linf.

Evaluate as `linf * -expm1(-k * (age - t0))` for accuracy near zero. When k is zero return zero before evaluating age differences, which can overflow for extreme finite ages. If subtraction of finite ages overflows, compute the scaled interval as `k*age - k*t0` so that very small growth rates still yield the correct finite exponent. A positive infinite exponent yields asymptotic length. Implementations must agree with shared fixtures and satisfy boundedness and monotonicity on this domain.

Provenance: the existing Growth.hpp Bertalanffy equation. Scientific literature citation and parameterization review remain pending; this development specification is not a declaration of scientific review completion. The original C++ entry point remains unchanged for compatibility and permits a broader historical domain.

# Selectivity — scientific specification 0.4.0

Eight native routines cover logistic, double-logistic and Gaussian selectivity, tabulated curves, and explicit grid normalization. The same functions apply to age or length; x, midpoints, peaks, widths and table knots must use one consistent coordinate unit. Mathematical coordinates can be negative or fractional. The caller supplies biological age/length restrictions.

## Scalar curves

All arguments must be finite real scalars, converted to double precision. Python, R and Julia reject logical and complex scalar values; C++ uses ordinary conversions to double. Domain violations raise `ValueError`, an R error, Julia `ArgumentError`, or `std::invalid_argument`. Floating-point tail underflow to zero is allowed. Scalar routines neither recycle nor broadcast inputs.

Define `sigmoid(z) = 1/(1+exp(-z))`.

| Routine and parameter order | Equation | Domain and interpretation |
|---|---|---|
| `selectivity_logistic(x, x50, slope)` | `sigmoid(slope*(x-x50))` | `slope > 0`, in reciprocal coordinate units; value at x50 is 0.5; derivative there is slope/4 |
| `selectivity_logistic95(x, x50, x95)` | `sigmoid(log(19)*(x-x50)/(x95-x50))` | `x95 > x50`; values are 0.5 at x50 and 0.95 at x95 |
| `selectivity_double_logistic(x, ascending50, ascending_slope, descending50, descending_slope)` | `sigmoid(ascending_slope*(x-ascending50)) * sigmoid(descending_slope*(descending50-x))` | Both slopes positive, `ascending50 <= descending50`; raw product, with no implicit peak normalization |
| `selectivity_normal(x, peak, sd)` | `exp(-0.5*((x-peak)/sd)^2)` | `sd > 0`; Gaussian shape with peak value one, not a probability density integrating to one |
| `selectivity_double_normal(x, peak, left_sd, right_sd)` | Normal shape with left_sd for `x < peak`, right_sd otherwise | Both widths positive; two Gaussian limbs share one peak of one |

All five scalar curves return values in [0,1]. Double-logistic midpoints describe the individual limbs, not necessarily points where their product is 0.5. Its peak is generally below one and need not lie exactly at the midpoint between limb locations when slopes differ. Evaluate both limbs directly: subtracting an ascending logistic from one can erase representable positive descending-tail values.

This double-normal variant has a single peak, no plateau, no mixtures and no separate endpoint controls. It is **not** an implementation of Stock Synthesis's multi-parameter double-normal pattern. Equal left/right widths recover `selectivity_normal`. Logistic shape parameterizations match their maturity counterparts on the latter's valid domains, but they are separately named biological APIs.

Implementations use stable logistic branches and scaled differences for extreme finite coordinates. The x50/x95 ratio supports even a coordinate span whose direct subtraction overflows, by scaling differences before division. Gaussian standardized differences similarly avoid spurious infinite z when a large width makes the actual standardized difference finite.

## Tabulated selectivity

`selectivity_tabulated(x, knots, values, extrapolation="constant")` returns linear interpolation between adjacent knots.

- x must be a finite real scalar. Knots and values must be finite real vectors of the same length, with at least two entries and strictly increasing knots. Duplicate or unsorted knots are rejected, not sorted or averaged.
- Values must be nonnegative. They are relative values and **may exceed one**. They are returned without hidden normalization, logarithms or truncation to one. An all-zero table is valid.
- At a knot, return its exact supplied value, including the first and last knot.
- `constant` holds the nearest endpoint value outside the table; this is the default.
- `zero` returns zero strictly outside the table; endpoint queries still return the supplied endpoint values, so discontinuities can occur there.
- `error` rejects queries strictly outside the table. It still interpolates inside and accepts endpoint queries.
- No linear extrapolation, spline interpolation or logarithmic interpolation is performed.

Within an interval `[lo,hi]`, use `f=(x-lo)/(hi-lo)` and the convex combination of endpoint values. Scale coordinate differences if the interval width overflows. Interpolation remains within the endpoint value range. Inputs are not mutated.

## Grid evaluation and normalization

`normalize_selectivity(values)` divides a nonempty vector of finite nonnegative samples by its positive sampled maximum. Empty, negative, nonfinite or all-zero inputs are rejected. The result has the same number and order of values, all in [0,1], with at least one value exactly one. Raw values need not be bounded by one. Extremely small ratios may underflow to zero.

`selectivity_on_grid(grid, evaluator, normalize=false)` evaluates a user-supplied scalar callable at each finite grid coordinate, preserving the input order and repeated coordinates. Grid must be a nonempty vector; it need not be sorted. Each callable result must be a finite, nonnegative real scalar; relative results above one are allowed. A raw all-zero result is valid. If normalize is true, apply `normalize_selectivity` and reject an all-zero result. The flag must be a scalar logical/Boolean in Python, R and Julia; C++ uses a bool parameter with ordinary conversions. Callable errors propagate.

Python and R use an optional third argument (`normalize=False` / `normalize=FALSE`); Julia uses keyword `normalize=true`; C++ uses the optional third bool argument. C++ accepts a scalar callable template; no separate compiled core is required in another language. Python returns lists, R/Julia numeric vectors, C++ `std::vector<double>`.

**Normalization is over the evaluated samples only.** It does not find the continuous maximum, change the original scalar curve, or normalize over an assumed age/length range. Changing the grid may change its normalization factor. A sampled Gaussian that misses the peak may be scaled upward; a double logistic may have a raw maximum below one. The caller should retain raw values or the scale factor when downstream interpretation requires them.

## Validation and provenance

The shared suite contains 52 scalar reference cases, 66 scalar rejection cases and 45 vector cases (27 reference, 18 rejection). Independent expectations come from 80-digit Decimal arithmetic in `reference/generate_selectivity_fixtures.py`, exported at 35 significant digits. Results below double's rounding range are exported as zero so Julia can parse them. Test tolerance is `1e-323 + 1e-12*abs(expected)`; tests deliberately retain small positive tails rather than hiding them behind a large absolute tolerance.

Native tests also cover symmetry, peak values, x50/x95 identities, maturity/logistic equivalence, unit scaling, unequal Gaussian widths, grid order and duplicates, interpolation at exact knots, endpoint policies, all-zero normalization rejection, nonmutation, malformed callback outputs and extreme coordinates. These are numerical checks; independent scientific review remains pending.

The logistic product follows the existing working `age::DoubleLogistic` equation, with direct stable evaluation of the descending limb. [NOAA Technical Memorandum NMFS–SEFSC–671, selectivity section](https://repository.library.noaa.gov/view/noaa/4847/noaa_4847_DS1.pdf) discusses logistic and double-logistic selectivity and peak rescaling. [FAO's selectivity manual](https://www.fao.org/4/X7788E/X7788E03.htm) describes bell-shaped selection curves and separate modeling of the two sides. [The Stock Synthesis technical equations](https://vlab.noaa.gov/documents/259399/1933976/Methot%2Band%2BWetzel%2B2013%2BAppendix%2BEquations%2Bin%2BSS.pdf/3ade9fcb-0458-4ebc-a25b-b8ce1da8dcce?download=true&t=1532620503560) illustrate why its plateau/tail-controlled double normal is a distinct parameterization. The equations and policies in this document are the precise CSTAR contract; linear interpolation and grid normalization are explicitly defined project choices.

## Legacy header audit

Root `Selectivity.hpp` now includes `<cmath>` itself and correctly documents s as the logistic coefficient (the derivative at its midpoint is s/4). Its existing working equations and argument orders remain unchanged. Legacy `age::Logistic(a50,s,a)` corresponds mathematically to `selectivity_logistic(a,a50,s)` for positive s. The old double logistic maps to the new x-first argument order with positive slopes and ordered midpoints.

Preexisting no-argument placeholder templates in that root header remain outside this module; no scientific implementation is inferred from their names. New packages expose only the eight routines specified here. Splines, plateau/tail-controlled shapes, exponential logistic and additional parameterizations require separate specifications before implementation.

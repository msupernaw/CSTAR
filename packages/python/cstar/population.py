"""Continuous mortality and annual age accounting; see specs/population.md."""
import math
from numbers import Real


def _check(condition):
    if not condition:
        raise ValueError("Input or result outside the population model domain")


def _scalar(*args):
    _check(all(isinstance(x, Real) and not isinstance(x, bool) for x in args))
    try:
        values = tuple(float(x) for x in args)
    except (OverflowError, ValueError) as error:
        raise ValueError("Input outside double range") from error
    _check(all(math.isfinite(x) and x >= 0 for x in values))
    return values


def _vector(values, empty=False):
    try:
        values = list(values)
    except TypeError as error:
        raise ValueError("Expected a real vector") from error
    _check(empty or len(values) > 0)
    return list(_scalar(*values))


def _matrix(values, columns=None):
    try:
        rows = list(values)
    except TypeError as error:
        raise ValueError("Expected fleet-by-age rows") from error
    result = [_vector(row) for row in rows]
    if result:
        columns = len(result[0]) if columns is None else columns
        _check(all(len(row) == columns for row in result))
    return result


def _sum(values):
    try:
        value = math.fsum(values)
    except OverflowError as error:
        raise ValueError("Sum exceeds double range") from error
    _check(math.isfinite(value))
    return value


def _exp(value):
    try:
        result = math.exp(value)
    except OverflowError as error:
        raise ValueError("Result exceeds double range") from error
    _check(math.isfinite(result))
    return result


def _logsum(terms):
    terms = [x for x in terms if x != -math.inf]
    if not terms:
        return 0.0
    maximum = max(terms)
    return _exp(maximum+math.log(_sum(math.exp(x-maximum) for x in terms)))


def _loss_log(numbers, rate, total, dt):
    if numbers == 0 or rate == 0 or dt == 0:
        return -math.inf
    u = total*dt
    if u < 1e-8:
        correction = math.log1p(-u/2+u*u/6-u*u*u/24)
        value = math.log(numbers)+math.log(rate)+math.log(dt)+correction
    else:
        value = math.log(numbers)+(math.log(rate)-math.log(total))+math.log(-math.expm1(-u))
    return min(math.log(numbers), value)


def _catch_inputs(numbers, fishing, total, dt):
    values = _scalar(numbers, fishing, total, dt)
    _check(values[1] <= values[2])
    return values


def total_mortality(natural, fishing_rates):
    """M + sum of nonnegative fleet F rates; an empty fleet vector is allowed."""
    natural, = _scalar(natural)
    fishing_rates = _vector(fishing_rates, empty=True)
    return _sum([natural]+fishing_rates)


def survivors_at_time(numbers, total, time):
    """N exp(-Z*time), evaluated without premature survival underflow."""
    numbers, total, time = _scalar(numbers, total, time)
    if numbers == 0 or total == 0 or time == 0:
        return numbers
    return min(numbers, _exp(math.log(numbers)-total*time))


def baranov_catch_numbers(numbers, fishing, total, dt):
    """N*(F/Z)*(1-exp(-Z*dt)); require 0<=F<=Z; zero Z implies zero catch."""
    numbers, fishing, total, dt = _catch_inputs(numbers, fishing, total, dt)
    return min(numbers, _exp(_loss_log(numbers, fishing, total, dt)))


def baranov_catch_biomass(numbers, weight, fishing, total, dt):
    """Baranov catch times nonnegative per-fish weight, in consistent weight units."""
    weight, = _scalar(weight)
    numbers, fishing, total, dt = _catch_inputs(numbers, fishing, total, dt)
    if weight == 0:
        return 0.0
    return _exp(_loss_log(numbers, fishing, total, dt)+math.log(weight))


def mortality_partition(numbers, natural, fishing_rates, dt):
    """Competing natural/fleet losses and survivors over a duration; named outputs."""
    numbers, natural, dt = _scalar(numbers, natural, dt)
    fishing_rates = _vector(fishing_rates, empty=True)
    total = total_mortality(natural, fishing_rates)
    return {"total_mortality": total, "survivors": survivors_at_time(numbers,total,dt),
            "natural_deaths": baranov_catch_numbers(numbers,natural,total,dt),
            "fleet_catch_numbers": [baranov_catch_numbers(numbers,f,total,dt) for f in fishing_rates]}


def fishing_mortality_at_age(fleet_rates, selectivity):
    """Fleet-by-age F = fleet rate * relative selectivity; no implicit normalization."""
    fleet_rates, selectivity = _vector(fleet_rates,empty=True), _matrix(selectivity)
    _check(len(fleet_rates) == len(selectivity))
    result = [[rate*s for s in row] for rate,row in zip(fleet_rates,selectivity)]
    _check(all(math.isfinite(x) for row in result for x in row))
    return result


def advance_numbers_at_age(numbers, total, recruitment, plus_group=True):
    """Advance one year/age class; add next-boundary recruits and optionally retain terminal survivors."""
    numbers, total = _vector(numbers), _vector(total)
    recruitment, = _scalar(recruitment)
    _check(len(numbers) == len(total) and isinstance(plus_group,bool))
    survivors = [survivors_at_time(n,z,1) for n,z in zip(numbers,total)]
    result = [recruitment]+survivors[:-1]
    if plus_group:
        result[-1] = _sum([result[-1],survivors[-1]])
    return result


def population_biomass(numbers, weights):
    """Sum N*weight across age classes, with no implicit unit conversion."""
    numbers, weights = _vector(numbers), _vector(weights)
    _check(len(numbers) == len(weights))
    return _logsum(math.log(n)+math.log(w) for n,w in zip(numbers,weights) if n > 0 and w > 0)


def spawning_biomass(numbers, weights, maturity, total, spawn_time, female_fraction=1.0):
    """Mature biomass at a within-year time in [0,1]; scalar female fraction in [0,1]."""
    numbers, weights, maturity, total = map(_vector,(numbers,weights,maturity,total))
    spawn_time, female_fraction = _scalar(spawn_time,female_fraction)
    _check(len(numbers) == len(weights) == len(maturity) == len(total))
    _check(spawn_time <= 1 and female_fraction <= 1 and all(m <= 1 for m in maturity))
    if female_fraction == 0:
        return 0.0
    return _logsum(math.log(n)+math.log(w)+math.log(m)+math.log(female_fraction)-z*spawn_time
                   for n,w,m,z in zip(numbers,weights,maturity,total) if n > 0 and w > 0 and m > 0)


def annual_population_step(numbers, natural, fishing, weights, maturity, recruitment,
                           spawn_time=0.0, female_fraction=1.0, plus_group=True):
    """One annual competing-mortality step; fishing rows=fleets, columns=ages."""
    numbers, natural, weights, maturity = map(_vector,(numbers,natural,weights,maturity))
    ages = len(numbers)
    _check(all(len(v) == ages for v in (natural,weights,maturity)))
    fishing = _matrix(fishing,ages)
    recruitment, spawn_time, female_fraction = _scalar(recruitment,spawn_time,female_fraction)
    _check(isinstance(plus_group,bool) and spawn_time <= 1 and female_fraction <= 1 and all(m <= 1 for m in maturity))
    totals = [total_mortality(natural[a],[row[a] for row in fishing]) for a in range(ages)]
    survivors = [survivors_at_time(n,z,1) for n,z in zip(numbers,totals)]
    natural_deaths = [baranov_catch_numbers(n,m,z,1) for n,m,z in zip(numbers,natural,totals)]
    catches = [[baranov_catch_numbers(numbers[a],row[a],totals[a],1) for a in range(ages)] for row in fishing]
    biomass = [[baranov_catch_biomass(numbers[a],weights[a],row[a],totals[a],1) for a in range(ages)] for row in fishing]
    return {"numbers_at_start": numbers[:], "total_mortality": totals, "survivors": survivors,
            "natural_deaths": natural_deaths, "catch_numbers": catches, "catch_biomass": biomass,
            "total_catch_numbers": _sum(x for row in catches for x in row),
            "total_catch_biomass": _sum(x for row in biomass for x in row),
            "biomass_start": population_biomass(numbers,weights),
            "spawning_biomass": spawning_biomass(numbers,weights,maturity,totals,spawn_time,female_fraction),
            "terminal_outflow": 0.0 if plus_group else survivors[-1],
            "numbers_next": advance_numbers_at_age(numbers,totals,recruitment,plus_group),
            "recruitment": recruitment}


def project_population(numbers, natural, fishing, weights, maturity, recruitments,
                       spawn_time=0.0, female_fraction=1.0, plus_group=True):
    """Deterministic annual projection with fixed biology/F and supplied next-boundary recruits.

    Returns numbers[boundary][age] and a list of annual step outputs; no implicit
    stock–recruit lag, feedback, growth fitting or stochastic deviations.
    """
    current, recruitments = _vector(numbers), _vector(recruitments)
    # Materialize iterables once; fixed inputs must remain available in every year.
    natural, fishing, weights, maturity = _vector(natural), _matrix(fishing,len(current)), _vector(weights), _vector(maturity)
    history, years = [current[:]], []
    for recruitment in recruitments:
        step = annual_population_step(current,natural,fishing,weights,maturity,recruitment,
                                      spawn_time,female_fraction,plus_group)
        years.append(step)
        current = step['numbers_next'][:]
        history.append(current[:])
    return {"numbers": history, "years": years}


__all__ = ["total_mortality", "survivors_at_time", "baranov_catch_numbers",
           "baranov_catch_biomass", "mortality_partition", "fishing_mortality_at_age",
           "advance_numbers_at_age", "population_biomass", "spawning_biomass",
           "annual_population_step", "project_population"]

"""Equilibrium per-recruit quantities and bounded SPR targets; specs/per_recruit.md."""
import math
from numbers import Integral
from .population import (_check, _scalar, _vector, _matrix, _sum, _exp, _loss_log,
                         total_mortality)


def _equilibrium_logs(total, plus_group):
    _check(isinstance(plus_group,bool))
    if plus_group:
        _check(total[-1] > 0)
    logs=[0.0]
    for z in total[:-1]:
        logs.append(logs[-1]-z)
    if plus_group:
        logs[-1] -= math.log(-math.expm1(-total[-1]))
    return logs


def _logtotal(terms):
    terms=[x for x in terms if x != -math.inf]
    if not terms:
        return -math.inf
    peak=max(terms)
    return peak+math.log(_sum(math.exp(x-peak) for x in terms))


def _model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group):
    natural,weights,maturity=map(_vector,(natural,weights,maturity))
    _check(len(natural) == len(weights) == len(maturity))
    fishing=_matrix(fishing,len(natural))
    spawn_time,female_fraction=_scalar(spawn_time,female_fraction)
    _check(spawn_time <= 1 and female_fraction <= 1 and all(m <= 1 for m in maturity))
    total=[total_mortality(m,[row[a] for row in fishing]) for a,m in enumerate(natural)]
    logs=_equilibrium_logs(total,plus_group)
    # A finite equilibrium abundance is a required public output, even at zero maturity.
    numbers=[_exp(x) for x in logs]
    spawn_terms=[l+math.log(w)+math.log(m)+math.log(female_fraction)-z*spawn_time
                 for l,w,m,z in zip(logs,weights,maturity,total)
                 if w > 0 and m > 0 and female_fraction > 0]
    log_spawning=_logtotal(spawn_terms)
    return natural,fishing,weights,maturity,total,logs,numbers,log_spawning


def _summary(model,plus_group):
    natural,fishing,weights,maturity,total,logs,numbers,log_spawning=model
    catch_logs=[[l+_loss_log(1,f,z,1) for l,f,z in zip(logs,row,total)] for row in fishing]
    yield_logs=[[c+math.log(w) if w > 0 else -math.inf for c,w in zip(row,weights)] for row in catch_logs]
    return {"numbers_per_recruit": numbers[:], "total_mortality": total[:],
            "survivors_per_recruit": [_exp(l-z) for l,z in zip(logs,total)],
            "natural_deaths_per_recruit": [_exp(l+_loss_log(1,m,z,1)) for l,m,z in zip(logs,natural,total)],
            "catch_numbers_per_recruit": [[_exp(x) for x in row] for row in catch_logs],
            "yield_per_recruit": [[_exp(x) for x in row] for row in yield_logs],
            "fleet_catch_numbers_per_recruit": [_exp(_logtotal(row)) for row in catch_logs],
            "fleet_yield_per_recruit": [_exp(_logtotal(row)) for row in yield_logs],
            "total_catch_numbers_per_recruit": _exp(_logtotal(x for row in catch_logs for x in row)),
            "total_yield_per_recruit": _exp(_logtotal(x for row in yield_logs for x in row)),
            "biomass_per_recruit": _exp(_logtotal(l+math.log(w) for l,w in zip(logs,weights) if w > 0)),
            "spawning_biomass_per_recruit": _exp(log_spawning),
            "terminal_outflow_per_recruit": 0.0 if plus_group else _exp(logs[-1]-total[-1])}


def equilibrium_numbers_per_recruit(total,plus_group=True):
    """Start-of-year equilibrium numbers per annual recruit; terminal Z must be positive for a plus group."""
    total=_vector(total)
    return [_exp(x) for x in _equilibrium_logs(total,plus_group)]


def per_recruit(natural,fishing,weights,maturity,spawn_time=0.0,female_fraction=1.0,plus_group=True):
    """Equilibrium numbers, fleet catches/yields, biomass and spawning biomass per annual recruit."""
    return _summary(_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group),plus_group)


def _baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group):
    model=_model(natural,[],weights,maturity,spawn_time,female_fraction,plus_group)
    _check(_exp(model[-1]) > 0)
    return model[-1]


def _ratio(log_spawning,log_baseline):
    return min(1.0,_exp(log_spawning-log_baseline))


def spawning_potential_ratio(natural,fishing,weights,maturity,spawn_time=0.0,female_fraction=1.0,plus_group=True):
    """Fished/unfished spawning biomass per recruit, as a fraction; requires a finite positive unfished baseline."""
    natural,weights,maturity=map(_vector,(natural,weights,maturity))
    fishing=_matrix(fishing,len(natural))
    baseline=_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group)
    model=_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group)
    return _ratio(model[-1],baseline)


def _mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group):
    natural,weights,maturity=map(_vector,(natural,weights,maturity))
    selectivity=_matrix(selectivity,len(natural));shares=_vector(fleet_shares)
    _check(len(shares) == len(selectivity) and abs(_sum(shares)-1) <= 1e-12)
    baseline=_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group)
    return natural,selectivity,shares,weights,maturity,baseline


def _fishing(level,selectivity,shares):
    return [[_exp(math.log(level)+math.log(share)+math.log(s)) if level > 0 and share > 0 and s > 0 else 0.0
             for s in row] for share,row in zip(shares,selectivity)]


def spr_curve(natural,selectivity,fleet_shares,fishing_levels,weights,maturity,
              spawn_time=0.0,female_fraction=1.0,plus_group=True):
    """SPR/YPR on a supplied fishing-scale grid with fixed fleet shares summing to one; grid order is preserved."""
    natural,selectivity,shares,weights,maturity,baseline=_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
    levels=_vector(fishing_levels)
    results=[];ratios=[]
    for level in levels:
        model=_model(natural,_fishing(level,selectivity,shares),weights,maturity,spawn_time,female_fraction,plus_group)
        results.append(_summary(model,plus_group));ratios.append(_ratio(model[-1],baseline))
    return {"fishing_levels": levels[:], "spr": ratios,
            "spawning_biomass_per_recruit": [r['spawning_biomass_per_recruit'] for r in results],
            "total_yield_per_recruit": [r['total_yield_per_recruit'] for r in results],
            "fleet_yield_per_recruit": [r['fleet_yield_per_recruit'][:] for r in results]}


def solve_spr_target(natural,selectivity,fleet_shares,weights,maturity,target,
                     fishing_lower=0.0,fishing_upper=10.0,spawn_time=0.0,female_fraction=1.0,
                     plus_group=True,spr_tolerance=1e-10,fishing_tolerance=1e-10,max_iterations=200):
    """Bounded bisection for fractional SPR; returns diagnostics, never silently expands bounds.

    Convergence requires the absolute SPR residual tolerance. Bracket-width or
    iteration limits alone do not establish convergence. See specs/per_recruit.md.
    """
    target,lo,hi,stol,ftol=_scalar(target,fishing_lower,fishing_upper,spr_tolerance,fishing_tolerance)
    _check(0 < target <= 1 and hi > lo and 0 < stol < 1 and ftol > 0)
    _check(isinstance(max_iterations,Integral) and not isinstance(max_iterations,bool) and 1 <= max_iterations <= 2147483647)
    natural,selectivity,shares,weights,maturity,baseline=_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
    def evaluate(level):
        model=_model(natural,_fishing(level,selectivity,shares),weights,maturity,spawn_time,female_fraction,plus_group)
        return _ratio(model[-1],baseline)
    low_spr,high_spr=evaluate(lo),evaluate(hi)
    evaluations=2
    def result(status,iterations,level=None,value=None):
        if level is None:
            level,value=(lo,low_spr) if abs(low_spr-target) <= abs(high_spr-target) else (hi,high_spr)
        return {"fishing_level": level,"spr": value,"target": target,"residual": value-target,
                "iterations": iterations,"evaluations": evaluations,"lower": lo,"upper": hi,
                "spr_lower": low_spr,"spr_upper": high_spr,
                "converged": status == 'converged',"status": status}
    if abs(low_spr-target) <= stol: return result('converged',0,lo,low_spr)
    if abs(high_spr-target) <= stol: return result('converged',0,hi,high_spr)
    if low_spr < target or high_spr > target: return result('not_bracketed',0)
    for iteration in range(1,max_iterations+1):
        middle=lo+(hi-lo)/2
        if hi-lo <= ftol*max(1.0,lo,hi) or middle == lo or middle == hi:
            return result('fishing_tolerance',iteration-1)
        value=evaluate(middle);evaluations+=1
        if abs(value-target) <= stol: return result('converged',iteration,middle,value)
        if value > target: lo,low_spr=middle,value
        else: hi,high_spr=middle,value
    return result('max_iterations',max_iterations)


__all__=["equilibrium_numbers_per_recruit","per_recruit","spawning_potential_ratio","spr_curve","solve_spr_target"]

"""Fixed-abundance catch curves and bounded inversion; specs/catch_inversion.md."""
import math
from numbers import Integral
from .population import (_check, _scalar, _vector, _matrix, _sum, _exp,
                         _loss_log, total_mortality, survivors_at_time)


def _logtotal(terms):
    terms=[x for x in terms if x != -math.inf]
    if not terms:
        return -math.inf
    peak=max(terms)
    return peak+math.log(_sum(math.exp(x-peak) for x in terms))


def _setup(numbers,natural,selectivity,fleet_shares,weights,dt):
    numbers,natural,weights=map(_vector,(numbers,natural,weights))
    _check(len(numbers) == len(natural) == len(weights))
    selectivity=_matrix(selectivity,len(numbers));shares=_vector(fleet_shares)
    _check(len(shares) == len(selectivity) and abs(_sum(shares)-1) <= 1e-12)
    dt,=_scalar(dt)
    return numbers,natural,selectivity,shares,weights,dt


def _state(setup,level):
    numbers,natural,selectivity,shares,weights,dt=setup
    fishing=[[_exp(math.log(level)+math.log(share)+math.log(s)) if level > 0 and share > 0 and s > 0 else 0.0
              for s in row] for share,row in zip(shares,selectivity)]
    total=[total_mortality(m,[row[a] for row in fishing]) for a,m in enumerate(natural)]
    counts=[[_loss_log(n,f,z,dt) for n,f,z in zip(numbers,row,total)] for row in fishing]
    biomass=[[c+math.log(w) if w > 0 else -math.inf for c,w in zip(row,weights)] for row in counts]
    return fishing,total,counts,biomass


def _summary(setup,level,state):
    numbers,natural,selectivity,shares,weights,dt=setup
    fishing,total,counts,biomass=state
    return {"fishing_level": level,"dt": dt,"numbers_at_start": numbers[:],
            "fishing_mortality": [row[:] for row in fishing],"total_mortality": total[:],
            "survivors": [survivors_at_time(n,z,dt) for n,z in zip(numbers,total)],
            "natural_deaths": [min(n,_exp(_loss_log(n,m,z,dt))) for n,m,z in zip(numbers,natural,total)],
            "catch_numbers": [[min(n,_exp(c)) for n,c in zip(numbers,row)] for row in counts],
            "catch_biomass": [[_exp(c) for c in row] for row in biomass],
            "fleet_catch_numbers": [_exp(_logtotal(row)) for row in counts],
            "fleet_catch_biomass": [_exp(_logtotal(row)) for row in biomass],
            "total_catch_numbers": _exp(_logtotal(c for row in counts for c in row)),
            "total_catch_biomass": _exp(_logtotal(c for row in biomass for c in row))}


def catch_at_fishing_level(numbers,natural,selectivity,fleet_shares,weights,fishing_level,dt=1.0):
    """Forward competing-fleet catches with F[j,a]=level*share[j]*selectivity[j,a]."""
    setup=_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
    level,=_scalar(fishing_level)
    return _summary(setup,level,_state(setup,level))


def catch_curve(numbers,natural,selectivity,fleet_shares,weights,fishing_levels,dt=1.0):
    """Forward catch totals and fleet summaries over an explicit fishing-scale grid; preserve order/duplicates."""
    setup=_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
    levels=_vector(fishing_levels)
    values=[_summary(setup,f,_state(setup,f)) for f in levels]
    return {"fishing_levels": levels[:],"total_catch_numbers": [v['total_catch_numbers'] for v in values],
            "total_catch_biomass": [v['total_catch_biomass'] for v in values],
            "fleet_catch_numbers": [v['fleet_catch_numbers'][:] for v in values],
            "fleet_catch_biomass": [v['fleet_catch_biomass'][:] for v in values]}


def _limit_log(setup,catch_type):
    numbers,natural,selectivity,shares,weights,dt=setup
    if dt == 0:
        return -math.inf
    terms=[]
    for a,n in enumerate(numbers):
        active=any(share > 0 and row[a] > 0 for share,row in zip(shares,selectivity))
        if active and n > 0 and (catch_type == 'numbers' or weights[a] > 0):
            terms.append(math.log(n)+(math.log(weights[a]) if catch_type == 'biomass' else 0.0))
    return _logtotal(terms)


def solve_catch_target(numbers,natural,selectivity,fleet_shares,weights,target,catch_type="numbers",
                       fishing_lower=0.0,fishing_upper=10.0,dt=1.0,catch_tolerance=1e-8,
                       relative_tolerance=1e-10,fishing_tolerance=1e-12,max_iterations=200):
    """Bounded fixed-mix catch inversion with physical-limit and non-identifiability diagnostics.

    Convergence requires abs(achieved-target) <= catch_tolerance + relative_tolerance*target.
    No bounds are expanded; see specs/catch_inversion.md for statuses and units.
    """
    _check(isinstance(catch_type,str) and catch_type in ('numbers','biomass'))
    target,lo,hi,atol,rtol,ftol=_scalar(target,fishing_lower,fishing_upper,catch_tolerance,relative_tolerance,fishing_tolerance)
    _check(hi > lo and 0 <= rtol < 1 and (atol > 0 or rtol > 0) and ftol > 0)
    _check(isinstance(max_iterations,Integral) and not isinstance(max_iterations,bool) and 1 <= max_iterations <= 2147483647)
    tolerance=atol+rtol*target
    _check(math.isfinite(tolerance))
    setup=_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
    def evaluate(level):
        state=_state(setup,level)
        logs=state[2] if catch_type == 'numbers' else state[3]
        return _exp(_logtotal(c for row in logs for c in row))
    low_catch,high_catch=evaluate(lo),evaluate(hi);evaluations=2
    def result(status,iterations,level=None,value=None):
        if level is None:
            level,value=(lo,low_catch) if abs(low_catch-target) <= abs(high_catch-target) else (hi,high_catch)
        return {"fishing_level": level,"achieved_catch": value,"target": target,"catch_type": catch_type,
                "residual": value-target,"residual_tolerance": tolerance,"iterations": iterations,"evaluations": evaluations,
                "lower": lo,"upper": hi,"catch_lower": low_catch,"catch_upper": high_catch,
                "converged": status == 'converged',"status": status}
    limit=_limit_log(setup,catch_type)
    if limit == -math.inf:
        return result('non_identifiable' if target == 0 else 'target_above_limit',0)
    # Conservative log-space comparison avoids falsely classifying roundoff at the asymptote.
    if target > 0 and math.log(target)-limit > 1e-12:
        return result('target_above_limit',0)
    if abs(low_catch-target) <= tolerance: return result('converged',0,lo,low_catch)
    if abs(high_catch-target) <= tolerance: return result('converged',0,hi,high_catch)
    if target < low_catch or target > high_catch: return result('not_bracketed',0)
    for iteration in range(1,max_iterations+1):
        middle=lo+(hi-lo)/2
        if hi-lo <= ftol*max(1.0,lo,hi) or middle == lo or middle == hi:
            return result('fishing_tolerance',iteration-1)
        value=evaluate(middle);evaluations+=1
        if abs(value-target) <= tolerance: return result('converged',iteration,middle,value)
        if value < target: lo,low_catch=middle,value
        else: hi,high_catch=middle,value
    return result('max_iterations',max_iterations)


__all__=["catch_at_fishing_level","catch_curve","solve_catch_target"]

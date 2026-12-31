# Native fixed-abundance catch inversion, using population.jl numerical kernels.
function _ci_logtotal(terms)
    terms=[x for x in terms if x != -Inf]
    isempty(terms) && return -Inf
    peak=maximum(terms)
    return peak+log(_pop_sum(exp.(terms.-peak)))
end
function _ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
    numbers=_pop_vector(numbers);natural=_pop_vector(natural);weights=_pop_vector(weights)
    _pop_check(length(numbers) == length(natural) == length(weights))
    selectivity=_pop_matrix(selectivity,length(numbers));shares=_pop_vector(fleet_shares)
    _pop_check(length(shares) == size(selectivity,1) && abs(_pop_sum(shares)-1) <= 1e-12)
    dt,=_pop_scalar(dt)
    return (numbers=numbers,natural=natural,selectivity=selectivity,shares=shares,weights=weights,dt=dt)
end
function _ci_state(input,level)
    fishing=[level > 0 && input.shares[f] > 0 && input.selectivity[f,a] > 0 ?
             _pop_exp(log(level)+log(input.shares[f])+log(input.selectivity[f,a])) : 0.0
             for f in axes(input.selectivity,1),a in axes(input.selectivity,2)]
    total=[total_mortality(m,fishing[:,a]) for (a,m) in enumerate(input.natural)]
    counts=[_pop_loss_log(input.numbers[a],fishing[f,a],total[a],input.dt) for f in axes(fishing,1),a in axes(fishing,2)]
    biomass=[input.weights[a] > 0 ? counts[f,a]+log(input.weights[a]) : -Inf for f in axes(fishing,1),a in axes(fishing,2)]
    return (fishing=fishing,total=total,counts=counts,biomass=biomass)
end
_ci_aggregate(logs)=_pop_exp(_ci_logtotal(vec(logs)))
function _ci_summary(input,level,state)
    n=length(input.numbers);nf=size(state.fishing,1)
    return (fishing_level=level,dt=input.dt,numbers_at_start=copy(input.numbers),fishing_mortality=copy(state.fishing),total_mortality=copy(state.total),
            survivors=[survivors_at_time(input.numbers[a],state.total[a],input.dt) for a in 1:n],
            natural_deaths=[min(input.numbers[a],_pop_exp(_pop_loss_log(input.numbers[a],input.natural[a],state.total[a],input.dt))) for a in 1:n],
            catch_numbers=[min(input.numbers[a],_pop_exp(state.counts[f,a])) for f in 1:nf,a in 1:n],catch_biomass=_pop_exp.(state.biomass),
            fleet_catch_numbers=[_pop_exp(_ci_logtotal(state.counts[f,:])) for f in 1:nf],
            fleet_catch_biomass=[_pop_exp(_ci_logtotal(state.biomass[f,:])) for f in 1:nf],
            total_catch_numbers=_ci_aggregate(state.counts),total_catch_biomass=_ci_aggregate(state.biomass))
end
"""Forward fixed-abundance catches for F[j,a]=level*share[j]*selectivity[j,a]; specs/catch_inversion.md."""
function catch_at_fishing_level(numbers,natural,selectivity,fleet_shares,weights,fishing_level,dt=1)
    input=_ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt);level,=_pop_scalar(fishing_level)
    return _ci_summary(input,level,_ci_state(input,level))
end
"""Catch totals and fleet summaries on an explicit fishing-scale grid; preserves order and duplicates."""
function catch_curve(numbers,natural,selectivity,fleet_shares,weights,fishing_levels,dt=1)
    input=_ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt);levels=_pop_vector(fishing_levels)
    counts=Float64[];biomass=Float64[];fleet_counts=zeros(length(levels),length(input.shares));fleet_biomass=copy(fleet_counts)
    for (i,level) in enumerate(levels)
        value=_ci_summary(input,level,_ci_state(input,level));push!(counts,value.total_catch_numbers);push!(biomass,value.total_catch_biomass)
        fleet_counts[i,:]=value.fleet_catch_numbers;fleet_biomass[i,:]=value.fleet_catch_biomass
    end
    return (fishing_levels=copy(levels),total_catch_numbers=counts,total_catch_biomass=biomass,fleet_catch_numbers=fleet_counts,fleet_catch_biomass=fleet_biomass)
end
function _ci_limit_log(input,type)
    input.dt == 0 && return -Inf
    terms=Float64[]
    for (a,n) in enumerate(input.numbers)
        active=any(share > 0 && input.selectivity[f,a] > 0 for (f,share) in enumerate(input.shares))
        if active && n > 0 && (type == "numbers" || input.weights[a] > 0)
            push!(terms,log(n)+(type == "biomass" ? log(input.weights[a]) : 0))
        end
    end
    return _ci_logtotal(terms)
end
"""Bounded numbers/biomass catch inversion with physical-limit, identifiability, residual and bracket diagnostics."""
function solve_catch_target(numbers,natural,selectivity,fleet_shares,weights,target,catch_type="numbers",
                            fishing_lower=0,fishing_upper=10,dt=1,catch_tolerance=1e-8,relative_tolerance=1e-10,
                            fishing_tolerance=1e-12,max_iterations=200)
    _pop_check(catch_type isa AbstractString && catch_type in ("numbers","biomass"))
    target,lo,hi,atol,rtol,ftol=_pop_scalar(target,fishing_lower,fishing_upper,catch_tolerance,relative_tolerance,fishing_tolerance)
    _pop_check(hi > lo && rtol < 1 && (atol > 0 || rtol > 0) && ftol > 0)
    _pop_check(max_iterations isa Integer && !(max_iterations isa Bool) && 1 <= max_iterations <= typemax(Int32))
    tolerance=atol+rtol*target;_pop_check(isfinite(tolerance))
    input=_ci_setup(numbers,natural,selectivity,fleet_shares,weights,dt)
    function evaluate(level)
        state=_ci_state(input,level)
        return _ci_aggregate(catch_type == "numbers" ? state.counts : state.biomass)
    end
    lc,hc=evaluate(lo),evaluate(hi);evaluations=2
    function result(status,iterations,level=nothing,value=nothing)
        if level === nothing
            level,value=abs(lc-target) <= abs(hc-target) ? (lo,lc) : (hi,hc)
        end
        return (fishing_level=level,achieved_catch=value,target=target,catch_type=catch_type,residual=value-target,residual_tolerance=tolerance,
                iterations=iterations,evaluations=evaluations,lower=lo,upper=hi,catch_lower=lc,catch_upper=hc,converged=status == "converged",status=status)
    end
    limit=_ci_limit_log(input,catch_type)
    limit == -Inf && return result(target == 0 ? "non_identifiable" : "target_above_limit",0)
    target > 0 && log(target)-limit > 1e-12 && return result("target_above_limit",0)
    abs(lc-target) <= tolerance && return result("converged",0,lo,lc)
    abs(hc-target) <= tolerance && return result("converged",0,hi,hc)
    (target < lc || target > hc) && return result("not_bracketed",0)
    for iteration in 1:max_iterations
        middle=lo+(hi-lo)/2
        (hi-lo <= ftol*max(1.0,lo,hi) || middle == lo || middle == hi) && return result("fishing_tolerance",iteration-1)
        value=evaluate(middle);evaluations+=1
        abs(value-target) <= tolerance && return result("converged",iteration,middle,value)
        if value < target
            lo,lc=middle,value
        else
            hi,hc=middle,value
        end
    end
    return result("max_iterations",max_iterations)
end

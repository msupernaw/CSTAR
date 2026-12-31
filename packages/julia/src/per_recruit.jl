# Native equilibrium per-recruit analysis; population.jl supplies numerical helpers.
function _pr_equilibrium_logs(total,plus_group)
    _pop_check(plus_group isa Bool)
    plus_group && _pop_check(last(total) > 0)
    logs=[0.0]
    for z in total[1:end-1]
        push!(logs,last(logs)-z)
    end
    plus_group && (logs[end]-=log(-expm1(-last(total))))
    return logs
end
function _pr_logtotal(terms)
    terms=[x for x in terms if x != -Inf]
    isempty(terms) && return -Inf
    peak=maximum(terms)
    return peak+log(_pop_sum(exp.(terms.-peak)))
end
function _pr_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group)
    natural=_pop_vector(natural);weights=_pop_vector(weights);maturity=_pop_vector(maturity)
    _pop_check(length(natural) == length(weights) == length(maturity))
    fishing=_pop_matrix(fishing,length(natural));spawn_time,female_fraction=_pop_scalar(spawn_time,female_fraction)
    _pop_check(spawn_time <= 1 && female_fraction <= 1 && all(m -> m <= 1,maturity))
    total=[total_mortality(m,fishing[:,a]) for (a,m) in enumerate(natural)]
    logs=_pr_equilibrium_logs(total,plus_group);numbers=_pop_exp.(logs)
    terms=[l+log(w)+log(m)+log(female_fraction)-z*spawn_time for (l,w,m,z) in zip(logs,weights,maturity,total)
           if w > 0 && m > 0 && female_fraction > 0]
    return (natural=natural,fishing=fishing,weights=weights,maturity=maturity,total=total,logs=logs,numbers=numbers,log_spawning=_pr_logtotal(terms))
end
function _pr_summary(model,plus_group)
    n=length(model.total);nf=size(model.fishing,1)
    catch_logs=[model.logs[a]+_pop_loss_log(1,model.fishing[f,a],model.total[a],1) for f in 1:nf,a in 1:n]
    yield_logs=[model.weights[a] > 0 ? catch_logs[f,a]+log(model.weights[a]) : -Inf for f in 1:nf,a in 1:n]
    return (numbers_per_recruit=copy(model.numbers),total_mortality=copy(model.total),
            survivors_per_recruit=_pop_exp.(model.logs-model.total),
            natural_deaths_per_recruit=[_pop_exp(model.logs[a]+_pop_loss_log(1,model.natural[a],model.total[a],1)) for a in 1:n],
            catch_numbers_per_recruit=_pop_exp.(catch_logs),yield_per_recruit=_pop_exp.(yield_logs),
            fleet_catch_numbers_per_recruit=[_pop_exp(_pr_logtotal(catch_logs[f,:])) for f in 1:nf],
            fleet_yield_per_recruit=[_pop_exp(_pr_logtotal(yield_logs[f,:])) for f in 1:nf],
            total_catch_numbers_per_recruit=_pop_exp(_pr_logtotal(vec(catch_logs))),
            total_yield_per_recruit=_pop_exp(_pr_logtotal(vec(yield_logs))),
            biomass_per_recruit=_pop_exp(_pr_logtotal([l+log(w) for (l,w) in zip(model.logs,model.weights) if w > 0])),
            spawning_biomass_per_recruit=_pop_exp(model.log_spawning),
            terminal_outflow_per_recruit=plus_group ? 0.0 : _pop_exp(last(model.logs)-last(model.total)))
end
"""Equilibrium start-of-year numbers per annual recruit; positive terminal Z is required for a plus group."""
function equilibrium_numbers_per_recruit(total,plus_group=true)
    total=_pop_vector(total)
    return _pop_exp.(_pr_equilibrium_logs(total,plus_group))
end
"""Fixed biology/F per-recruit numbers, fleet catches/yields, biomass and spawning biomass; specs/per_recruit.md."""
function per_recruit(natural,fishing,weights,maturity,spawn_time=0,female_fraction=1,plus_group=true)
    return _pr_summary(_pr_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group),plus_group)
end
function _pr_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group)
    value=_pr_model(natural,zeros(0,length(natural)),weights,maturity,spawn_time,female_fraction,plus_group).log_spawning
    _pop_check(_pop_exp(value) > 0)
    return value
end
_pr_ratio(value,baseline)=min(1.0,_pop_exp(value-baseline))
"""Fractional fished/unfished spawning biomass per recruit; finite positive unfished baseline required."""
function spawning_potential_ratio(natural,fishing,weights,maturity,spawn_time=0,female_fraction=1,plus_group=true)
    natural=_pop_vector(natural);weights=_pop_vector(weights);maturity=_pop_vector(maturity)
    baseline=_pr_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group)
    return _pr_ratio(_pr_model(natural,fishing,weights,maturity,spawn_time,female_fraction,plus_group).log_spawning,baseline)
end
function _pr_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
    natural=_pop_vector(natural);weights=_pop_vector(weights);maturity=_pop_vector(maturity)
    selectivity=_pop_matrix(selectivity,length(natural));shares=_pop_vector(fleet_shares)
    _pop_check(length(shares) == size(selectivity,1) && abs(_pop_sum(shares)-1) <= 1e-12)
    return (natural=natural,selectivity=selectivity,shares=shares,weights=weights,maturity=maturity,
            baseline=_pr_baseline(natural,weights,maturity,spawn_time,female_fraction,plus_group))
end
function _pr_fishing(level,selectivity::Matrix{Float64},shares::Vector{Float64})
    return [level > 0 && shares[f] > 0 && selectivity[f,a] > 0 ? _pop_exp(log(level)+log(shares[f])+log(selectivity[f,a])) : 0.0
            for f in axes(selectivity,1),a in axes(selectivity,2)]
end
"""SPR and fleet yields over a supplied fishing-scale grid; fixed fleet shares sum to one; grid order is retained."""
function spr_curve(natural,selectivity,fleet_shares,fishing_levels,weights,maturity,spawn_time=0,female_fraction=1,plus_group=true)
    mix=_pr_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
    levels=_pop_vector(fishing_levels);ratios=Float64[];spawning=Float64[];yields=Float64[]
    fleet_yields=zeros(length(levels),length(mix.shares))
    for (i,level) in enumerate(levels)
        model=_pr_model(mix.natural,_pr_fishing(level,mix.selectivity,mix.shares),mix.weights,mix.maturity,spawn_time,female_fraction,plus_group)
        value=_pr_summary(model,plus_group);push!(ratios,_pr_ratio(model.log_spawning,mix.baseline))
        push!(spawning,value.spawning_biomass_per_recruit);push!(yields,value.total_yield_per_recruit);fleet_yields[i,:]=value.fleet_yield_per_recruit
    end
    return (fishing_levels=copy(levels),spr=ratios,spawning_biomass_per_recruit=spawning,total_yield_per_recruit=yields,fleet_yield_per_recruit=fleet_yields)
end
"""Bounded bisection for fractional SPR, with residual, bracket, iteration/evaluation counts and failure status."""
function solve_spr_target(natural,selectivity,fleet_shares,weights,maturity,target,fishing_lower=0,fishing_upper=10,
                          spawn_time=0,female_fraction=1,plus_group=true,spr_tolerance=1e-10,fishing_tolerance=1e-10,max_iterations=200)
    target,lo,hi,stol,ftol=_pop_scalar(target,fishing_lower,fishing_upper,spr_tolerance,fishing_tolerance)
    _pop_check(0 < target <= 1 && hi > lo && 0 < stol < 1 && ftol > 0)
    _pop_check(max_iterations isa Integer && !(max_iterations isa Bool) && 1 <= max_iterations <= typemax(Int32))
    mix=_pr_mix(natural,selectivity,fleet_shares,weights,maturity,spawn_time,female_fraction,plus_group)
    evaluate(level)=_pr_ratio(_pr_model(mix.natural,_pr_fishing(level,mix.selectivity,mix.shares),mix.weights,mix.maturity,spawn_time,female_fraction,plus_group).log_spawning,mix.baseline)
    ls,hs=evaluate(lo),evaluate(hi);evaluations=2
    function result(status,iterations,level=nothing,value=nothing)
        if level === nothing
            level,value=abs(ls-target) <= abs(hs-target) ? (lo,ls) : (hi,hs)
        end
        return (fishing_level=level,spr=value,target=target,residual=value-target,iterations=iterations,evaluations=evaluations,
                lower=lo,upper=hi,spr_lower=ls,spr_upper=hs,converged=status == "converged",status=status)
    end
    abs(ls-target) <= stol && return result("converged",0,lo,ls)
    abs(hs-target) <= stol && return result("converged",0,hi,hs)
    (ls < target || hs > target) && return result("not_bracketed",0)
    for iteration in 1:max_iterations
        middle=lo+(hi-lo)/2
        (hi-lo <= ftol*max(1.0,lo,hi) || middle == lo || middle == hi) && return result("fishing_tolerance",iteration-1)
        value=evaluate(middle);evaluations+=1
        abs(value-target) <= stol && return result("converged",iteration,middle,value)
        if value > target
            lo,ls=middle,value
        else
            hi,hs=middle,value
        end
    end
    return result("max_iterations",max_iterations)
end

# Continuous mortality and annual age accounting; see specs/population.md.
_pop_check(condition) = condition || throw(ArgumentError("Input or result outside the population model domain"))
function _pop_scalar(values...)
    _pop_check(all(x -> x isa Real && !(x isa Bool),values))
    result=Float64.(values)
    _pop_check(all(x -> isfinite(x) && x >= 0,result))
    return result
end
function _pop_vector(values; empty=false)
    _pop_check(values isa AbstractVector && (empty || !isempty(values)))
    return Float64[_pop_scalar(x)[1] for x in values]
end
function _pop_matrix(values,columns=nothing)
    _pop_check(values isa AbstractMatrix && size(values,2) > 0)
    columns === nothing || _pop_check(size(values,2) == columns)
    result=Matrix{Float64}(undef,size(values))
    for i in axes(values,1), j in axes(values,2)
        result[i,j]=_pop_scalar(values[i,j])[1]
    end
    return result
end
function _pop_sum(values)
    result=sum(values)
    _pop_check(isfinite(result))
    return Float64(result)
end
_pop_exp(x)=(value=exp(x);_pop_check(isfinite(value));value)
function _pop_logsum(terms)
    terms=[x for x in terms if x != -Inf]
    isempty(terms) && return 0.0
    peak=maximum(terms)
    return _pop_exp(peak+log(_pop_sum(exp.(terms.-peak))))
end
function _pop_catch_inputs(numbers,fishing,total,dt)
    result=_pop_scalar(numbers,fishing,total,dt)
    _pop_check(result[2] <= result[3])
    return result
end
function _pop_loss_log(numbers,rate,total,dt)
    (numbers == 0 || rate == 0 || dt == 0) && return -Inf
    u=total*dt
    if u < 1e-8
        correction=log1p(-u/2+u*u/6-u*u*u/24)
        value=log(numbers)+log(rate)+log(dt)+correction
    else
        value=log(numbers)+(log(rate)-log(total))+log(-expm1(-u))
    end
    return min(log(numbers),value)
end

"""M + sum of nonnegative fleet F rates; an empty fleet vector is valid."""
function total_mortality(natural,fishing_rates)
    natural,=_pop_scalar(natural)
    fishing_rates=_pop_vector(fishing_rates;empty=true)
    return _pop_sum(vcat(natural,fishing_rates))
end
"""N exp(-Z*time), avoiding premature survival underflow."""
function survivors_at_time(numbers,total,time)
    numbers,total,time=_pop_scalar(numbers,total,time)
    (numbers == 0 || total == 0 || time == 0) && return numbers
    return min(numbers,_pop_exp(log(numbers)-total*time))
end
"""N F/Z (1-exp(-Z*dt)); require 0<=F<=Z. Zero Z implies zero catch."""
function baranov_catch_numbers(numbers,fishing,total,dt)
    numbers,fishing,total,dt=_pop_catch_inputs(numbers,fishing,total,dt)
    return min(numbers,_pop_exp(_pop_loss_log(numbers,fishing,total,dt)))
end
"""Baranov catch in consistent weight units; evaluated without premature count underflow."""
function baranov_catch_biomass(numbers,weight,fishing,total,dt)
    weight,=_pop_scalar(weight)
    numbers,fishing,total,dt=_pop_catch_inputs(numbers,fishing,total,dt)
    weight == 0 && return 0.0
    return _pop_exp(_pop_loss_log(numbers,fishing,total,dt)+log(weight))
end
"""Competing natural and fleet deaths and survivors over an arbitrary nonnegative duration."""
function mortality_partition(numbers,natural,fishing_rates,dt)
    numbers,natural,dt=_pop_scalar(numbers,natural,dt)
    fishing_rates=_pop_vector(fishing_rates;empty=true)
    total=total_mortality(natural,fishing_rates)
    return (total_mortality=total,survivors=survivors_at_time(numbers,total,dt),
            natural_deaths=baranov_catch_numbers(numbers,natural,total,dt),
            fleet_catch_numbers=[baranov_catch_numbers(numbers,f,total,dt) for f in fishing_rates])
end
"""Fleet-by-age F = fleet rate * relative selectivity; no implicit normalization."""
function fishing_mortality_at_age(fleet_rates,selectivity)
    fleet_rates=_pop_vector(fleet_rates;empty=true);selectivity=_pop_matrix(selectivity)
    _pop_check(length(fleet_rates) == size(selectivity,1))
    result=selectivity.*reshape(fleet_rates,:,1)
    _pop_check(all(isfinite,result))
    return result
end
"""One annual age shift, next-boundary recruits, and optional retention of terminal survivors."""
function advance_numbers_at_age(numbers,total,recruitment,plus_group=true)
    numbers=_pop_vector(numbers);total=_pop_vector(total);recruitment,=_pop_scalar(recruitment)
    _pop_check(length(numbers) == length(total) && plus_group isa Bool)
    survivors=[survivors_at_time(n,z,1) for (n,z) in zip(numbers,total)]
    result=vcat(recruitment,survivors[1:end-1])
    if plus_group
        result[end]=_pop_sum([result[end],survivors[end]])
    end
    return result
end
"""Sum N*weight across age classes with consistent explicit weight units."""
function population_biomass(numbers,weights)
    numbers=_pop_vector(numbers);weights=_pop_vector(weights)
    _pop_check(length(numbers) == length(weights))
    return _pop_logsum([log(n)+log(w) for (n,w) in zip(numbers,weights) if n > 0 && w > 0])
end
"""Mature biomass at spawn_time in [0,1], with scalar female_fraction in [0,1]."""
function spawning_biomass(numbers,weights,maturity,total,spawn_time,female_fraction=1)
    numbers=_pop_vector(numbers);weights=_pop_vector(weights);maturity=_pop_vector(maturity);total=_pop_vector(total)
    spawn_time,female_fraction=_pop_scalar(spawn_time,female_fraction)
    _pop_check(length(numbers) == length(weights) == length(maturity) == length(total))
    _pop_check(spawn_time <= 1 && female_fraction <= 1 && all(m -> m <= 1,maturity))
    female_fraction == 0 && return 0.0
    return _pop_logsum([log(n)+log(w)+log(m)+log(female_fraction)-z*spawn_time
                       for (n,w,m,z) in zip(numbers,weights,maturity,total) if n > 0 && w > 0 && m > 0])
end
"""One annual competing-mortality step; fishing matrix rows=fleets, columns=ages."""
function annual_population_step(numbers,natural,fishing,weights,maturity,recruitment,
                                spawn_time=0,female_fraction=1,plus_group=true)
    numbers=_pop_vector(numbers);natural=_pop_vector(natural);weights=_pop_vector(weights);maturity=_pop_vector(maturity)
    ages=length(numbers)
    _pop_check(length(natural) == ages && length(weights) == ages && length(maturity) == ages)
    fishing=_pop_matrix(fishing,ages)
    recruitment,spawn_time,female_fraction=_pop_scalar(recruitment,spawn_time,female_fraction)
    _pop_check(plus_group isa Bool && spawn_time <= 1 && female_fraction <= 1 && all(m -> m <= 1,maturity))
    totals=[total_mortality(natural[a],fishing[:,a]) for a in 1:ages]
    survivors=[survivors_at_time(n,z,1) for (n,z) in zip(numbers,totals)]
    natural_deaths=[baranov_catch_numbers(n,m,z,1) for (n,m,z) in zip(numbers,natural,totals)]
    catches=[baranov_catch_numbers(numbers[a],fishing[f,a],totals[a],1) for f in axes(fishing,1), a in 1:ages]
    biomass=[baranov_catch_biomass(numbers[a],weights[a],fishing[f,a],totals[a],1) for f in axes(fishing,1), a in 1:ages]
    return (numbers_at_start=copy(numbers),total_mortality=totals,survivors=survivors,natural_deaths=natural_deaths,
            catch_numbers=catches,catch_biomass=biomass,total_catch_numbers=_pop_sum(catches),
            total_catch_biomass=_pop_sum(biomass),biomass_start=population_biomass(numbers,weights),
            spawning_biomass=spawning_biomass(numbers,weights,maturity,totals,spawn_time,female_fraction),
            terminal_outflow=plus_group ? 0.0 : last(survivors),
            numbers_next=advance_numbers_at_age(numbers,totals,recruitment,plus_group),recruitment=recruitment)
end
"""Fixed-biology/F projection with supplied next-boundary recruits; numbers rows are annual boundaries."""
function project_population(numbers,natural,fishing,weights,maturity,recruitments,
                            spawn_time=0,female_fraction=1,plus_group=true)
    current=_pop_vector(numbers);recruitments=_pop_vector(recruitments)
    natural=_pop_vector(natural);fishing=_pop_matrix(fishing,length(current))
    weights=_pop_vector(weights);maturity=_pop_vector(maturity)
    history=zeros(length(recruitments)+1,length(current));history[1,:]=current
    years=NamedTuple[]
    for (y,recruitment) in enumerate(recruitments)
        step=annual_population_step(current,natural,fishing,weights,maturity,recruitment,spawn_time,female_fraction,plus_group)
        push!(years,step);current=copy(step.numbers_next);history[y+1,:]=current
    end
    return (numbers=history,years=years)
end

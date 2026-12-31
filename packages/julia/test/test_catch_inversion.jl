using CSTAR, Test
_ci_test_vec(text)=text in ("","~") ? Float64[] : parse.(Float64,split(replace(text,';'=>'|'),'|'))
_ci_test_mat(text)=permutedims(hcat([_ci_test_vec(row) for row in split(text,';')]...))
_ci_test_flat(x::AbstractMatrix)=vec(permutedims(x))
_ci_test_flat(x::AbstractVector)=collect(x)
_ci_test_flat(x::Real)=[x]
function _ci_test_close(actual,expected,atol=1e-323)
    actual,expected=_ci_test_flat(actual),_ci_test_flat(expected)
    @test length(actual) == length(expected)
    @test all(isfinite,actual) && all(x -> x >= 0,actual)
    @test all(abs.(actual.-expected) .<= atol .+ 1e-12.*abs.(expected))
end
_ci_test_rows(name)=[split(chomp(line),',') for line in readlines(joinpath(@__DIR__,"../../../tests/fixtures",name))[2:end]]
@testset "catch inversion" begin
    results=Dict()
    for c in _ci_test_rows("catch_forward_cases.csv")
        n,m,s,shares,w=_ci_test_vec(c[2]),_ci_test_vec(c[3]),_ci_test_mat(c[4]),_ci_test_vec(c[5]),_ci_test_vec(c[6])
        value=catch_at_fishing_level(n,m,s,shares,w,parse(Float64,c[7]),parse(Float64,c[8]));results[c[1]]=value
        @test size(value.fishing_mortality) == size(s) && size(value.catch_numbers) == size(s) && size(value.catch_biomass) == size(s)
        _ci_test_close(value.survivors+value.natural_deaths+vec(sum(value.catch_numbers;dims=1)),n,1e-12)
        _ci_test_close(sum(value.fleet_catch_numbers),value.total_catch_numbers,1e-12)
        _ci_test_close(sum(value.fleet_catch_biomass),value.total_catch_biomass,1e-12)
        @test n == _ci_test_vec(c[2]) && s == _ci_test_mat(c[4])
    end
    for c in _ci_test_rows("catch_forward_expected.csv")
        _ci_test_close(getproperty(results[c[1]],Symbol(c[2])),_ci_test_vec(c[3]))
    end
    curves=Dict()
    for c in _ci_test_rows("catch_curve_cases.csv")
        n,m,s,shares,w=_ci_test_vec(c[2]),_ci_test_vec(c[3]),_ci_test_mat(c[4]),_ci_test_vec(c[5]),_ci_test_vec(c[6])
        levels,dt=_ci_test_vec(c[7]),parse(Float64,c[8])
        value=catch_curve(n,m,s,shares,w,levels,dt);curves[c[1]]=value
        @test value.fishing_levels == levels && size(value.fleet_catch_numbers) == (length(levels),length(shares))
        for (i,f) in enumerate(levels)
            forward=catch_at_fishing_level(n,m,s,shares,w,f,dt)
            _ci_test_close(value.total_catch_numbers[i],forward.total_catch_numbers)
            _ci_test_close(value.total_catch_biomass[i],forward.total_catch_biomass)
        end
        @test issorted(value.total_catch_numbers[sortperm(levels)])
    end
    for c in _ci_test_rows("catch_curve_expected.csv")
        _ci_test_close(getproperty(curves[c[1]],Symbol(c[2])),_ci_test_vec(c[3]))
    end
    for c in _ci_test_rows("catch_targets.csv")
        n,m,s,shares,w=_ci_test_vec(c[2]),_ci_test_vec(c[3]),_ci_test_mat(c[4]),_ci_test_vec(c[5]),_ci_test_vec(c[6])
        target,lo,hi,dt=parse(Float64,c[7]),parse(Float64,c[9]),parse(Float64,c[10]),parse(Float64,c[11])
        atol,rtol=parse(Float64,c[12]),parse(Float64,c[13])
        value=solve_catch_target(n,m,s,shares,w,target,c[8],lo,hi,dt,atol,rtol,parse(Float64,c[14]),parse(Int,c[15]))
        @test value.status == c[16] && value.converged == (c[16] == "converged")
        @test abs(value.fishing_level-parse(Float64,c[17])) <= 2e-8
        _ci_test_close(value.achieved_catch,parse(Float64,c[18]),2e-7)
        @test value.residual == value.achieved_catch-target && value.residual_tolerance == atol+rtol*target
        @test value.evaluations == 2+value.iterations
        @test lo <= value.lower <= value.fishing_level <= value.upper <= hi && value.catch_lower <= value.catch_upper+1e-10
        if parse(Int,c[19]) >= 0
            @test value.iterations == parse(Int,c[19])
        end
        if value.converged
            @test abs(value.residual) <= value.residual_tolerance
        end
        rates=fishing_mortality_at_age(value.fishing_level.*shares,s);independent=0.0
        for a in eachindex(n)
            z=total_mortality(m[a],rates[:,a])
            for f in axes(rates,1)
                independent+=c[8] == "numbers" ? baranov_catch_numbers(n[a],rates[f,a],z,dt) : baranov_catch_biomass(n[a],w[a],rates[f,a],z,dt)
            end
        end
        _ci_test_close(value.achieved_catch,independent,1e-10)
    end
    n,m,s,shares,w=[100,50],[.2,.3],[.2 1;1 .5],[.7,.3],[1,3]
    for f in (0,.01,.1,.7,2)
        forward=catch_at_fishing_level(n,m,s,shares,w,f)
        for metric in ("numbers","biomass")
            target=metric == "numbers" ? forward.total_catch_numbers : forward.total_catch_biomass
            value=solve_catch_target(n,m,s,shares,w,target,metric,0,3)
            @test value.converged && abs(value.fishing_level-f) <= 2e-8
        end
        annual=annual_population_step(n,m,forward.fishing_mortality,w,[0,1],0)
        _ci_test_close(forward.total_catch_biomass,annual.total_catch_biomass)
        _ci_test_close(forward.total_catch_numbers,catch_at_fishing_level(n,m./2,s,shares,w,f/2,2).total_catch_numbers)
    end
    value=catch_at_fishing_level(n,m,s,shares,w,.5);value.numbers_at_start[1]=999;value.fishing_mortality[1,1]=999
    @test n == [100,50] && s == [.2 1;1 .5]
    invalid=(()->catch_at_fishing_level([],[],zeros(0,1),[],[],0),
      ()->catch_at_fishing_level([1],[0,0],ones(1,1),[1],[1],0),()->catch_at_fishing_level([1],[0],ones(1,2),[1],[1],0),
      ()->catch_at_fishing_level([1],[0],fill(-1,1,1),[1],[1],0),()->catch_at_fishing_level([1],[0],ones(1,1),[.5],[1],0),
      ()->catch_at_fishing_level([1],[0],ones(1,1),[-1],[1],0),()->catch_at_fishing_level([1],[0],ones(1,1),[1],[-1],0),
      ()->catch_at_fishing_level([1],[0],ones(1,1),[1],[1],-1),()->catch_at_fishing_level([1],[0],ones(1,1),[1],[1],0,-1),
      ()->catch_at_fishing_level([0],[1e308],fill(1e308,1,1),[1],[1],1e308),
      ()->catch_at_fishing_level([1e308],[0],ones(1,1),[1],[1e308],1),
      ()->catch_curve([1],[0],ones(1,1),[1],[1],[]),()->catch_curve([1],[0],ones(1,1),[1],[1],[NaN]))
    for fn in invalid
        @test_throws ArgumentError fn()
    end
    base=([100],[.2],ones(1,1),[1],[2])
    for t in (-1,NaN)
        @test_throws ArgumentError solve_catch_target(base...,t)
    end
    @test_throws ArgumentError solve_catch_target(base...,50,"weight")
    @test_throws ArgumentError solve_catch_target(base...,50,1)
    for (lo,hi,dt,atol,rtol,ftol,maxit) in ((0,0,1,1e-8,1e-10,1e-12,200),(-1,10,1,1e-8,1e-10,1e-12,200),
        (0,10,-1,1e-8,1e-10,1e-12,200),(0,10,1,-1,1e-10,1e-12,200),(0,10,1,1e-8,1,1e-12,200),
        (0,10,1,0,0,1e-12,200),(0,10,1,1e-8,1e-10,0,200),(0,10,1,1e-8,1e-10,1e-12,0),
        (0,10,1,1e-8,1e-10,1e-12,1.5),(0,10,1,1e-8,1e-10,1e-12,true))
        @test_throws ArgumentError solve_catch_target(base...,50,"numbers",lo,hi,dt,atol,rtol,ftol,maxit)
    end
    @test_throws ArgumentError solve_catch_target(base...,1e308,"numbers",0,10,1,1e308,.9)
    for bad in (true,[],im,"1")
        @test_throws ArgumentError catch_at_fishing_level([bad],[0],ones(1,1),[1],[1],0)
    end
end

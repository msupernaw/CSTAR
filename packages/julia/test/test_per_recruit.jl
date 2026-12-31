using CSTAR, Test
_pr_test_vec(text)=text in ("","~") ? Float64[] : parse.(Float64,split(replace(text,';'=>'|'),'|'))
_pr_test_mat(text,n)=text == "~" ? zeros(0,n) : permutedims(hcat([_pr_test_vec(row) for row in split(text,';')]...))
_pr_test_flat(x::AbstractMatrix)=vec(permutedims(x))
_pr_test_flat(x::AbstractVector)=collect(x)
_pr_test_flat(x::Real)=[x]
function _pr_test_close(actual,expected,atol=1e-323)
    actual,expected=_pr_test_flat(actual),_pr_test_flat(expected)
    @test length(actual) == length(expected)
    @test all(isfinite,actual) && all(x -> x >= 0,actual)
    @test all(abs.(actual.-expected) .<= atol .+ 1e-12.*abs.(expected))
end
_pr_test_rows(name)=[split(chomp(line),',') for line in readlines(joinpath(@__DIR__,"../../../tests/fixtures",name))[2:end]]
@testset "per recruit and SPR" begin
    for cells in _pr_test_rows("per_recruit_equilibrium.csv")
        total,plus=_pr_test_vec(cells[1]),cells[2] == "1"
        if cells[3] == "error"
            @test_throws ArgumentError equilibrium_numbers_per_recruit(total,plus)
        else
            _pr_test_close(equilibrium_numbers_per_recruit(total,plus),_pr_test_vec(cells[3]))
        end
    end
    results=Dict()
    for c in _pr_test_rows("per_recruit_cases.csv")
        m=_pr_test_vec(c[2]);f=_pr_test_mat(c[3],length(m));w=_pr_test_vec(c[4]);mat=_pr_test_vec(c[5]);plus=c[8] == "1"
        value=per_recruit(m,f,w,mat,parse(Float64,c[6]),parse(Float64,c[7]),plus);results[c[1]]=value
        @test size(value.catch_numbers_per_recruit) == size(f) && size(value.yield_per_recruit) == size(f)
        _pr_test_close(advance_numbers_at_age(value.numbers_per_recruit,value.total_mortality,1,plus),value.numbers_per_recruit,1e-12)
        _pr_test_close(sum(value.natural_deaths_per_recruit)+value.total_catch_numbers_per_recruit+value.terminal_outflow_per_recruit,1,1e-12)
    end
    for c in _pr_test_rows("per_recruit_expected.csv")
        _pr_test_close(getproperty(results[c[1]],Symbol(c[2])),_pr_test_vec(c[3]))
    end
    curves=Dict()
    for c in _pr_test_rows("spr_curve_cases.csv")
        m=_pr_test_vec(c[2]);s=_pr_test_mat(c[3],length(m));shares=_pr_test_vec(c[4]);w=_pr_test_vec(c[5]);mat=_pr_test_vec(c[6])
        t,ff,plus,levels=parse(Float64,c[7]),parse(Float64,c[8]),c[9] == "1",_pr_test_vec(c[10])
        value=spr_curve(m,s,shares,levels,w,mat,t,ff,plus);curves[c[1]]=value
        @test value.fishing_levels == levels && size(value.fleet_yield_per_recruit) == (length(levels),length(shares))
        for (i,level) in enumerate(levels)
            f=fishing_mortality_at_age(level.*shares,s)
            _pr_test_close(value.spr[i],spawning_potential_ratio(m,f,w,mat,t,ff,plus))
            _pr_test_close(sum(value.fleet_yield_per_recruit[i,:]),value.total_yield_per_recruit[i],1e-12)
        end
    end
    for c in _pr_test_rows("spr_curve_expected.csv")
        _pr_test_close(getproperty(curves[c[1]],Symbol(c[2])),_pr_test_vec(c[3]))
    end
    for c in _pr_test_rows("spr_targets.csv")
        m=_pr_test_vec(c[2])
        value=solve_spr_target(m,_pr_test_mat(c[3],length(m)),_pr_test_vec(c[4]),_pr_test_vec(c[5]),_pr_test_vec(c[6]),
            parse(Float64,c[7]),parse(Float64,c[8]),parse(Float64,c[9]),parse(Float64,c[10]),parse(Float64,c[11]),
            c[12] == "1",parse(Float64,c[13]),parse(Float64,c[14]),parse(Int,c[15]))
        @test value.status == c[16] && value.converged == (c[16] == "converged")
        @test abs(value.fishing_level-parse(Float64,c[17])) <= 2e-8
        _pr_test_close(value.spr,parse(Float64,c[18]),2e-10)
        @test value.residual == value.spr-value.target
        @test value.evaluations == 2+value.iterations
        @test value.lower <= value.fishing_level <= value.upper && value.spr_lower+1e-12 >= value.spr_upper
        if parse(Int,c[19]) >= 0
            @test value.iterations == parse(Int,c[19])
        end
        if value.converged
            @test abs(value.residual) <= parse(Float64,c[13])
        end
    end
    m=fill(.2,3);f=[.1 .2 .3;.05 .1 .15];w=[1,2,4];mat=[0,.5,1]
    value=per_recruit(m,f,w,mat,.25,.5);projected=project_population(zeros(3),m,f,w,mat,ones(300),.25,.5)
    _pr_test_close(projected.numbers[end,:],value.numbers_per_recruit,1e-10)
    _pr_test_close(last(projected.years).spawning_biomass,value.spawning_biomass_per_recruit,1e-10)
    _pr_test_close(last(projected.years).total_catch_biomass,value.total_yield_per_recruit,1e-10)
    _pr_test_close(per_recruit(m,f,2 .* w,mat,.25,.5).total_yield_per_recruit,2*value.total_yield_per_recruit)
    _pr_test_close(spawning_potential_ratio(m,f,w,mat,.25,.5),spawning_potential_ratio(m,f,w,mat,.25,1))
    curve=spr_curve(m,[0 .5 1;.2 1 .5],[.6,.4],[0,.1,.5,1],w,mat,.25,.5)
    @test first(curve.spr) == 1 && issorted(curve.spr;rev=true)
    invalid=(()->equilibrium_numbers_per_recruit([1],1),()->per_recruit([],zeros(0,1),[],[]),
      ()->per_recruit([.2],zeros(1,2),[1],[1]),()->per_recruit([.2],fill(-1,1,1),[1],[1]),
      ()->per_recruit([.2],zeros(0,1),[-1],[1]),()->per_recruit([.2],zeros(0,1),[1],[2]),
      ()->per_recruit([.2],zeros(0,1),[1],[1],1.1),()->per_recruit([.2],zeros(0,1),[1],[1],0,1.1),
      ()->per_recruit([0],zeros(0,1),[1],[0]),()->spawning_potential_ratio([0],fill(.2,1,1),[1],[1]),
      ()->spawning_potential_ratio([.2],zeros(0,1),[1],[0]),()->spawning_potential_ratio([.2],zeros(0,1),[1],[1],0,0),
      ()->spr_curve([.2],ones(1,1),[.5],[0,1],[1],[1]),()->spr_curve([.2],ones(1,1),[-1],[0,1],[1],[1]),
      ()->spr_curve([.2],ones(1,1),[1],[],[1],[1]),()->spr_curve([.2],ones(1,1),[1],[-1],[1],[1]))
    for fn in invalid
        @test_throws ArgumentError fn()
    end
    base=([.2],ones(1,1),[1],[2],[1])
    for target in (0,1.1)
        @test_throws ArgumentError solve_spr_target(base...,target)
    end
    for (lo,hi,stol,ftol,maxit) in ((0,0,1e-10,1e-10,200),(-1,10,1e-10,1e-10,200),
                                  (0,10,0,1e-10,200),(0,10,1,1e-10,200),(0,10,1e-10,0,200),
                                  (0,10,1e-10,1e-10,0),(0,10,1e-10,1e-10,1.5),(0,10,1e-10,1e-10,true))
        @test_throws ArgumentError solve_spr_target(base...,.4,lo,hi,0,1,true,stol,ftol,maxit)
    end
    for bad in (true,[],im,"1")
        @test_throws ArgumentError equilibrium_numbers_per_recruit([bad])
    end
end

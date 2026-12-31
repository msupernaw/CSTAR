using CSTAR, Test
_pop_test_vec(text)=text in ("","~") ? Float64[] : parse.(Float64,split(replace(text,';'=>'|'),'|'))
function _pop_test_mat(text,ages)
    text == "~" && return zeros(0,ages)
    rows=[_pop_test_vec(row) for row in split(text,';')]
    return permutedims(hcat(rows...))
end
_pop_test_flat(x::AbstractMatrix)=vec(permutedims(x))
_pop_test_flat(x::AbstractVector)=collect(x)
_pop_test_flat(x::Real)=[x]
function _pop_test_close(actual,expected,atol=1e-323)
    actual,expected=_pop_test_flat(actual),_pop_test_flat(expected)
    @test length(actual) == length(expected)
    @test all(isfinite,actual) && all(x -> x >= 0,actual)
    @test all(abs.(actual.-expected) .<= atol .+ 1e-12.*abs.(expected))
end
@testset "population" begin
    fixture_dir=joinpath(@__DIR__,"../../../tests/fixtures")
    for filename in ("population.csv","population_invalid.csv")
        for line in readlines(joinpath(fixture_dir,filename))[2:end]
            cells=split(chomp(line),',');args=parse.(Float64,filter(!isempty,cells[2:6]))
            fn=getfield(CSTAR,Symbol(cells[1]))
            if filename == "population_invalid.csv"
                @test_throws ArgumentError fn(args...)
            else
                _pop_test_close(fn(args...),parse(Float64,cells[7]))
            end
        end
    end
    projections=Dict()
    for line in readlines(joinpath(fixture_dir,"population_scenarios.csv"))[2:end]
        cells=split(chomp(line),',')
        n,m=_pop_test_vec(cells[2]),_pop_test_vec(cells[3]);f=_pop_test_mat(cells[4],length(n))
        w,mat,r=_pop_test_vec(cells[5]),_pop_test_vec(cells[6]),_pop_test_vec(cells[7])
        result=project_population(n,m,f,w,mat,r,parse(Float64,cells[8]),parse(Float64,cells[9]),cells[10] == "1")
        projections[cells[1]]=result
        @test size(result.numbers) == (length(r)+1,length(n))
        for (y,step) in enumerate(result.years)
            @test size(step.catch_numbers) == size(f) && size(step.catch_biomass) == size(f)
            _pop_test_close(step.survivors+step.natural_deaths+vec(sum(step.catch_numbers;dims=1)),step.numbers_at_start,1e-12)
            _pop_test_close(sum(step.numbers_next)+step.terminal_outflow,sum(step.survivors)+r[y],1e-12)
            combined=sum(baranov_catch_numbers(step.numbers_at_start[a],sum(f[:,a]),step.total_mortality[a],1) for a in eachindex(n))
            _pop_test_close(step.total_catch_numbers,combined,1e-12)
            _pop_test_close(step.total_catch_biomass,sum(step.catch_numbers.*reshape(w,1,:)),1e-12)
        end
        @test n == _pop_test_vec(cells[2])
    end
    for line in readlines(joinpath(fixture_dir,"population_expected.csv"))[2:end]
        cells=split(chomp(line),',');year=parse(Int,cells[2]);result=projections[cells[1]]
        actual=year == -1 ? result.numbers : getproperty(result.years[year+1],Symbol(cells[3]))
        _pop_test_close(actual,_pop_test_vec(cells[4]))
    end
    for n in (0,100,1e6),m in (0,.2,1),f in (Float64[],[0,0],[.1,.2]),dt in (0,.1,1,5)
        part=mortality_partition(n,m,f,dt)
        _pop_test_close(part.survivors+part.natural_deaths+sum(part.fleet_catch_numbers),n,1e-12)
        _pop_test_close(sum(part.fleet_catch_numbers),baranov_catch_numbers(n,sum(f),part.total_mortality,dt),1e-12)
    end
    _pop_test_close(fishing_mortality_at_age([.1,.2],[1 0 2;0 1 2]),[.1 0 .2;0 .2 .4])
    @test size(fishing_mortality_at_age(Float64[],zeros(0,2))) == (0,2)
    _pop_test_close(baranov_catch_numbers(100,.2,.5,1),baranov_catch_numbers(100,.1,.25,2))
    _pop_test_close(advance_numbers_at_age([80],[log(2.0)],10),[50])
    _pop_test_close(advance_numbers_at_age([80],[log(2.0)],10,false),[10])
    _pop_test_close(population_biomass([100,50],[1,2]),200)
    _pop_test_close(spawning_biomass([100,50],[1,2],[.5,1],[0,0],0,.5),75)
    _pop_test_close(spawning_biomass([100,50],[1,2],[.5,1],[.2,.4],1),population_biomass([survivors_at_time(100,.2,1),survivors_at_time(50,.4,1)],[.5,2]))
    invalid=(()->total_mortality(-1,[]),()->total_mortality(0,[-1]),()->total_mortality(1e308,[1e308]),
      ()->total_mortality(0,[NaN]),()->mortality_partition(-1,0,[],1),()->mortality_partition(1,0,[Inf],0),
      ()->fishing_mortality_at_age([1],zeros(0,2)),()->fishing_mortality_at_age([1],zeros(1,0)),
      ()->fishing_mortality_at_age([1],fill(-1,1,1)),()->fishing_mortality_at_age([1e308],fill(1e308,1,1)),
      ()->advance_numbers_at_age([],[],0),()->advance_numbers_at_age([1],[0,0],0),
      ()->advance_numbers_at_age([1],[0],-1),()->advance_numbers_at_age([1],[0],0,1),()->advance_numbers_at_age([1e308],[0],1e308),
      ()->population_biomass([1],[]),()->population_biomass([1e308],[1e308]),
      ()->spawning_biomass([1],[1],[2],[0],0),()->spawning_biomass([1],[1],[1],[0],1.1),
      ()->spawning_biomass([1],[1],[1],[0],0,1.1),()->spawning_biomass([1],[1],[1],[-1],0,0),
      ()->annual_population_step([1],[0],zeros(1,2),[1],[1],0),()->annual_population_step([1],[0],zeros(0,1),[1],[2],0),
      ()->annual_population_step([1],[0],zeros(0,1),[1],[1],0,0,1,1),
      ()->project_population([1],[0],zeros(0,1),[1],[1],[]),()->project_population([1],[0],zeros(0,1),[1],[1],[0,-1]))
    for fn in invalid
        @test_throws ArgumentError fn()
    end
    for value in (true,[],im,"1")
        @test_throws ArgumentError survivors_at_time(value,0,1)
    end
    n,f=[100,50],[.1 .2]
    result=project_population(n,[.1,.1],f,[1,2],[0,1],[10,10])
    @test n == [100,50] && f == [.1 .2]
    value=result.numbers[2,1];result.years[1].numbers_next[1]=999
    @test result.numbers[2,1] == value && result.years[2].numbers_at_start[1] == value
end

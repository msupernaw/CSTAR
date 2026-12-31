using CSTAR, Test
_sel_test_vector(text) = isempty(text) ? Float64[] : parse.(Float64,split(text,'|'))
function _sel_test_close(actual,expected)
    @test length(actual) == length(expected)
    @test all(isfinite,actual) && all(x -> x >= 0,actual)
    @test all(abs.(actual.-expected) .<= 1e-323 .+ 1e-12.*abs.(expected))
end
@testset "selectivity" begin
    for filename in ("selectivity.csv","selectivity_invalid.csv")
        fixture=joinpath(@__DIR__,"../../../tests/fixtures",filename)
        for line in readlines(fixture)[2:end]
            cells=split(chomp(line),',')
            args=parse.(Float64,filter(!isempty,cells[2:6]))
            fn=getfield(CSTAR,Symbol(cells[1]))
            if filename == "selectivity_invalid.csv"
                @test_throws ArgumentError fn(args...)
            else
                actual=fn(args...)
                _sel_test_close([actual],[parse(Float64,cells[7])])
                @test actual <= 1
            end
        end
    end
    fixture=joinpath(@__DIR__,"../../../tests/fixtures/selectivity_vectors.csv")
    for line in readlines(fixture)[2:end]
        cells=split(chomp(line),',')
        values=_sel_test_vector(cells[4])
        fn=cells[1] == "normalize_selectivity" ? () -> normalize_selectivity(values) :
            () -> selectivity_tabulated(parse(Float64,cells[2]),_sel_test_vector(cells[3]),values,cells[5])
        if cells[6] == "error"
            @test_throws ArgumentError fn()
        else
            actual=fn()
            actual=actual isa AbstractVector ? actual : [actual]
            _sel_test_close(actual,_sel_test_vector(cells[6]))
        end
    end
    ascending=[selectivity_logistic(x,5,.7) for x in -10:20]
    @test issorted(ascending)
    for x in -10:20
        _sel_test_close([selectivity_logistic(x,5,.7)],[maturity_logistic(x,5,.7)])
        _sel_test_close([selectivity_logistic95(x,5,10)],[selectivity_logistic(x,5,log(19.0)/5)])
        _sel_test_close([selectivity_normal(x,5,2)],[selectivity_double_normal(x,5,2,2)])
        _sel_test_close([selectivity_normal(5-x,5,2)],[selectivity_normal(5+x,5,2)])
        _sel_test_close([selectivity_double_logistic(x,-2,1,2,1)],[selectivity_double_logistic(-x,-2,1,2,1)])
    end
    _sel_test_close([selectivity_normal(5,5,2),selectivity_double_normal(5,5,1,3)],[1,1])
    _sel_test_close([selectivity_double_normal(4,5,1,3)],[selectivity_double_normal(8,5,1,3)])
    _sel_test_close([selectivity_logistic95(10,5,10)],[.95])
    @test selectivity_double_logistic(40,0,1,0,1) > 0
    grid=[4,0,2,2,-1]
    curve(x)=selectivity_double_logistic(x,0,1,4,1)
    raw=selectivity_on_grid(grid,curve)
    _sel_test_close(raw,curve.(grid))
    @test maximum(raw) < 1
    scaled=selectivity_on_grid(grid,curve;normalize=true)
    _sel_test_close(scaled,raw./maximum(raw))
    @test maximum(scaled) == 1
    @test grid == [4,0,2,2,-1]
    _sel_test_close(selectivity_on_grid([0,1],x -> 0),[0,0])
    _sel_test_close(normalize_selectivity([2,4,1]),[.5,1,.25])
    @test first(selectivity_on_grid([1,2],x -> selectivity_normal(x,0,1);normalize=true)) == 1
    for (g,fn,flag) in (([],curve,false),([NaN],curve,false),([0],nothing,false),
                       ([0],x -> -1,false),([0],x -> NaN,false),([0],x -> Inf,false),
                       ([0],x -> true,false),([0],x -> [1],false),([0],x -> 0,true),([0],curve,1))
        @test_throws ArgumentError selectivity_on_grid(g,fn;normalize=flag)
    end
    for value in (true,[],1+im,"1")
        @test_throws ArgumentError selectivity_normal(value,0,1)
    end
    knots,values=[0,1,2],[2,4,0]
    for (x,v) in zip(knots,values)
        @test selectivity_tabulated(x,knots,values) == v
    end
    @test selectivity_tabulated(0,knots,values,"zero") == 2
    @test selectivity_tabulated(-1,knots,values,"zero") == 0
    for x in (-1,0,.25,1,1.75,2,3)
        _sel_test_close([selectivity_tabulated(x,knots,values)],[selectivity_tabulated(x*10,[0,10,20],values)])
        _sel_test_close([selectivity_logistic(x,1,2)],[selectivity_logistic(x*10,10,.2)])
        _sel_test_close([selectivity_normal(x,1,2)],[selectivity_normal(x*10,10,20)])
    end
    @test knots == [0,1,2] && values == [2,4,0]
    for bad in ([true,false],[[0],1],["0","1"],zeros(2,1))
        @test_throws ArgumentError selectivity_tabulated(0,bad,[0,1])
        @test_throws ArgumentError normalize_selectivity(bad)
    end
end

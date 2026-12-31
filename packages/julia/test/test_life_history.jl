using CSTAR, Test
@testset "life history" begin
    for filename in ("life_history.csv", "life_history_invalid.csv")
        fixture = joinpath(@__DIR__, "../../../tests/fixtures",filename)
        for line in readlines(fixture)[2:end]
            cells = split(chomp(line), ',')
            name = cells[1]
            args = parse.(Float64, filter(!isempty,cells[2:8]))
            fn = getfield(CSTAR,Symbol(name))
            if filename == "life_history_invalid.csv"
                @test_throws ArgumentError fn(args...)
            else
                actual, expected = fn(args...), parse(Float64,cells[9])
                atol = endswith(name,"_length_probability") ? 1e-300 : 1e-12
                @test isfinite(actual)
                @test abs(actual-expected) <= atol+1e-12*abs(expected)
            end
        end
    end
    for age in (0,.01,1,5,20)
        size = von_bertalanffy(100,.2,0,age)
        @test von_bertalanffy_age(100,.2,0,size) ≈ age atol=1e-10
        @test von_bertalanffy_update(100,.2,size,1) ≈ von_bertalanffy(100,.2,0,age+1)
        @test weight_length(length_weight(size,.01,3),.01,3) ≈ size atol=1e-10
        @test mortality_from_survival(survival(.2,age+1),age+1) ≈ .2
    end
    for age in (-10,0,10)
        @test richards_growth(100,.2,0,1,age) ≈ logistic_growth(100,.2,0,age)
        @test richards_growth(100,.2,0,1e-9,age) ≈ gompertz_growth(100,.2,0,age) atol=1e-6
    end
    for b in (-2,0,1e-12,2)
        sizes = [schnute_growth(10,20,0,10,.2,b,t) for t in 0:10]
        @test issorted(sizes)
        @test all(x -> 10 <= x <= 20, sizes)
    end
    key = age_length_key([10,20],[1,2],[-Inf,10,20,Inf])
    @test size(key) == (2,3)
    @test all(abs.(sum(key;dims=2).-1) .< 1e-12)
    @test all(x -> 0 <= x <= 1, key)
    key = age_length_key([10,20],[.2,.5],[0,10,20,Inf],"lognormal")
    @test all(abs.(sum(key;dims=2).-1) .< 1e-12)
    @test sum(age_length_key([10],[1],[10,11])) < .5
    for args in (([],[],[0,1]),([10],[1,2],[0,1]),([10],[0],[0,1]),
                 ([10],[1],[0,2,1]),([10],[1],[0,0]),([10],[1],[0,1],"bad"),
                 ([10],[1],[-1,1],"lognormal"))
        @test_throws ArgumentError age_length_key(args...)
    end
    for value in (true, [], "1", 1+im)
        @test_throws ArgumentError length_weight(value,1,3)
    end
    eggs = [allometric_fecundity(von_bertalanffy(100,.2,0,age),2,3)*maturity_logistic95(age,3,6) for age in 0:10]
    @test eggs[1] == 0
    @test issorted(eggs)
end

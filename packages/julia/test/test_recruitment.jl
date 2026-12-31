using CSTAR, Test
@testset "recruitment" begin
    for filename in ("recruitment.csv","recruitment_invalid.csv")
        fixture = joinpath(@__DIR__,"../../../tests/fixtures",filename)
        for line in readlines(fixture)[2:end]
            cells = split(chomp(line),',')
            args = parse.(Float64,filter(!isempty,cells[2:5]))
            fn = getfield(CSTAR,Symbol(cells[1]))
            if filename == "recruitment_invalid.csv"
                @test_throws ArgumentError fn(args...)
            else
                actual, expected = fn(args...),parse(Float64,cells[6])
                @test isfinite(actual) && actual >= 0
                @test abs(actual-expected) <= 1e-323+1e-12*abs(expected)
            end
        end
    end
    r0, phi0 = 100, 5
    s0 = r0*phi0
    for h in (.2,.3,.75,.99,prevfloat(1.0))
        @test beverton_holt_steepness(r0,phi0,h,s0) ≈ r0
        @test beverton_holt_steepness(r0,phi0,h,.2*s0) ≈ h*r0
    end
    for h in (.2,.3,.75,1,2)
        a = log(5*h)/.8
        @test ricker_steepness(r0,phi0,h,s0) ≈ r0
        @test ricker_steepness(r0,phi0,h,.2*s0) ≈ h*r0
        for s in (0,1,50,100,500,1000)
            @test ricker(exp(a)/phi0,a/s0,s) ≈ ricker_equilibrium(r0,phi0,a,s) atol=1e-10
            @test ricker_equilibrium(r0,phi0,a,s) ≈ ricker_steepness(r0,phi0,h,s) atol=1e-10
        end
    end
    for h in (.3,.75,.99), s in (0,1,50,100,500,1000)
        @test beverton_holt(4*h*r0/(5*h-1),s0*(1-h)/(5*h-1),s) ≈ beverton_holt_steepness(r0,phi0,h,s) atol=1e-10
    end
    for s in (0,.1,1,10,100)
        @test shepherd(2,50,1,s) ≈ beverton_holt(100,50,s) atol=1e-10
        @test deriso(2,.1,-1,s) ≈ beverton_holt(20,10,s) atol=1e-10
        @test deriso(2,.1,0,s) ≈ ricker(2,.1,s) atol=1e-10
        for c in (-1e-10,1e-10)
            @test deriso(2,.1,c,s) ≈ ricker(2,.1,s) atol=1e-7
        end
        @test beverton_holt_dep(100,50,1,s) ≈ beverton_holt(100,50,s) atol=1e-10
        @test beverton_holt_steepness(100,5,.2,s) ≈ s/5 atol=1e-10
        @test ricker_steepness(100,5,.2,s) ≈ s/5 atol=1e-10
        @test beverton_holt(100,50,s) ≈ beverton_holt(100,500,s*10) atol=1e-10
        @test ricker(2,.1,s) ≈ ricker(.2,.01,s*10) atol=1e-10
    end
    @test beverton_holt_dep(100,100,2,10) ≈ 50
    for model in (s -> beverton_holt(100,50,s),s -> beverton_holt_dep(100,100,2,s))
        values = model.(0:99)
        @test issorted(values)
        @test all(x -> 0 <= x <= 100,values)
    end
    @test ricker(2,.1,10) > ricker(2,.1,20)
    for value in (true,[],1+im,"1")
        @test_throws ArgumentError constant_recruitment(value)
    end
    spawning = sum(1000*length_weight(von_bertalanffy(100,.2,0,age),.01,3)*maturity_logistic95(age,3,6) for age in 1:10)
    @test beverton_holt(1000,spawning,spawning) ≈ 500
end

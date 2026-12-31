using CSTAR, Test
fixture = joinpath(@__DIR__, "../../../tests/fixtures/von_bertalanffy.csv")
@testset "growth" begin
    for line in readlines(fixture)[2:end]
        linf, k, t0, age, expected = parse.(Float64, split(line, ','))
        actual = von_bertalanffy(linf, k, t0, age)
        @test isfinite(actual)
        @test abs(actual-expected) <= 1e-12 + 1e-12*abs(expected)
    end
    for args in [(0,1,0,1), (-1,1,0,1), (100,-1,0,1), (100,1,0,-1),
                 (Inf,1,0,1), (100,NaN,0,1), (true,1,0,1)]
        @test_throws ArgumentError von_bertalanffy(args...)
    end
    lengths = [von_bertalanffy(100,.2,0,age) for age in 0:99]
    @test issorted(lengths)
    @test all(x -> 0 <= x <= 100, lengths)
end
include("test_life_history.jl")
include("test_recruitment.jl")
include("test_selectivity.jl")
include("test_population.jl")
include("test_per_recruit.jl")
include("test_catch_inversion.jl")
include("test_observations.jl")
include("test_overdispersion.jl")
include("test_ageing_error.jl")
include("test_estimation.jl")
include("../../../examples/estimation.jl")
include("test_stochastic_recruitment.jl")
include("../../../examples/stochastic_recruitment.jl")
include("test_fit_diagnostics.jl")
include("test_uncertainty.jl")
include("test_profiling.jl")
include("test_box_gradient.jl")
include("test_adaptive_profiling.jl")
include("../../../examples/profile_coverage.jl")
include("test_bootstrap.jl")
include("../../../examples/bootstrap_coverage.jl")

# julia --project=packages/julia examples/recruitment.jl
using CSTAR
r0, phi0, h = 100, 5, .75
s0 = r0*phi0
for depletion in (0,.1,.2,.5,1,2)
    println((depletion=depletion,
             beverton_holt=beverton_holt_steepness(r0,phi0,h,depletion*s0),
             ricker=ricker_steepness(r0,phi0,h,depletion*s0)))
end
@assert abs(beverton_holt_steepness(r0,phi0,h,.2*s0)-h*r0) < 1e-10
@assert abs(ricker_steepness(r0,phi0,h,.2*s0)-h*r0) < 1e-10
@assert abs(ricker_equilibrium(r0,phi0,3,s0)-r0) < 1e-10

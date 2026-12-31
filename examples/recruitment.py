"""PYTHONPATH=packages/python python3 examples/recruitment.py"""
from cstar import beverton_holt_steepness, ricker_steepness, ricker_equilibrium

r0, phi0, h = 100, 5, .75
s0 = r0*phi0
print('depletion,beverton_holt,ricker')
for depletion in (0,.1,.2,.5,1,2):
    spawning = depletion*s0
    print(depletion,beverton_holt_steepness(r0,phi0,h,spawning),
          ricker_steepness(r0,phi0,h,spawning),sep=',')
assert abs(beverton_holt_steepness(r0,phi0,h,.2*s0)-h*r0) < 1e-10
assert abs(ricker_steepness(r0,phi0,h,.2*s0)-h*r0) < 1e-10
assert abs(ricker_equilibrium(r0,phi0,3,s0)-r0) < 1e-10

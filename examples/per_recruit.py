"""PYTHONPATH=packages/python python3 examples/per_recruit.py

Illustrative SPR=0.4 target with fixed fleet shares; no MSY/recruitment claim.
Lengths cm, weights grams, annual age classes 1..8 with terminal 8+.
"""
from cstar import (von_bertalanffy,length_weight,maturity_logistic95,
                   selectivity_logistic95,selectivity_double_normal,
                   spr_curve,solve_spr_target,spawning_potential_ratio,
                   fishing_mortality_at_age)

ages=list(range(1,9));natural=[.2]*8
weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[maturity_logistic95(a,3,5) for a in ages]
selectivity=[[selectivity_logistic95(a,2,4) for a in ages],
             [selectivity_double_normal(a,4,1.5,2) for a in ages]]
shares=[.6,.4]
curve=spr_curve(natural,selectivity,shares,[0,.1,.2,.4,.8],weights,maturity,.25,.5)
print('fishing_scale,SPR,yield_g_per_recruit')
for f,spr,y in zip(curve['fishing_levels'],curve['spr'],curve['total_yield_per_recruit']):
    print(f,spr,y,sep=',')
answer=solve_spr_target(natural,selectivity,shares,weights,maturity,.4,0,5,.25,.5)
print(answer)
assert answer['converged'] and abs(answer['residual']) <= 1e-10
fishing=fishing_mortality_at_age([answer['fishing_level']*share for share in shares],selectivity)
assert abs(spawning_potential_ratio(natural,fishing,weights,maturity,.25,.5)-.4) <= 1e-10

"""PYTHONPATH=packages/python python3 examples/catch_inversion.py

Recover a known single-year fishing scale from a two-fleet catch, then advance
one year. Lengths cm, weights grams; the starting abundance is supplied.
"""
from cstar import (von_bertalanffy,length_weight,maturity_logistic95,
                   selectivity_logistic95,selectivity_double_normal,
                   catch_at_fishing_level,solve_catch_target,annual_population_step)

ages=list(range(1,7));numbers=[1000,800,600,400,200,100];natural=[.2]*6
weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[maturity_logistic95(a,3,5) for a in ages]
selectivity=[[selectivity_logistic95(a,2,4) for a in ages],
             [selectivity_double_normal(a,4,1.5,2) for a in ages]]
shares=[.6,.4];known_level=.35
forward=catch_at_fishing_level(numbers,natural,selectivity,shares,weights,known_level)
answer=solve_catch_target(numbers,natural,selectivity,shares,weights,forward['total_catch_biomass'],'biomass',0,2)
print(answer)
assert answer['converged'] and abs(answer['fishing_level']-known_level) <= 2e-8
recovered=catch_at_fishing_level(numbers,natural,selectivity,shares,weights,answer['fishing_level'])
year=annual_population_step(numbers,natural,recovered['fishing_mortality'],weights,maturity,500,.25,.5)
assert abs(year['total_catch_biomass']-forward['total_catch_biomass']) <= answer['residual_tolerance']+1e-8
print('Next annual boundary:',year['numbers_next'])
impossible=solve_catch_target([100],[.2],[[1]],[1],[2],101)
assert impossible['status']=='target_above_limit' and not impossible['converged']

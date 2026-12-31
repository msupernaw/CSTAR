"""PYTHONPATH=packages/python python3 examples/population.py

Ages 1..6 with terminal 6+; length in cm, weight in grams, annual rates.
Recruitment is an explicit constant next-boundary scenario, not an inferred lag.
"""
import math
from cstar import (von_bertalanffy,length_weight,maturity_logistic95,
                   selectivity_logistic95,selectivity_double_normal,
                   fishing_mortality_at_age,constant_recruitment,project_population)

ages=list(range(1,7))
weights=[length_weight(von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[maturity_logistic95(a,3,5) for a in ages]
selectivity=[[selectivity_logistic95(a,2,4) for a in ages],
             [selectivity_double_normal(a,4,1.5,2) for a in ages]]
fishing=fishing_mortality_at_age([.15,.1],selectivity)
initial=[1000,800,600,400,200,100]
recruitments=[constant_recruitment(500)]*5
result=project_population(initial,[.2]*6,fishing,weights,maturity,recruitments,.25,.5)
print('year,biomass_start_g,spawning_biomass_g,catch_numbers,catch_biomass_g')
for y,step in enumerate(result['years']):
    print(y,step['biomass_start'],step['spawning_biomass'],step['total_catch_numbers'],step['total_catch_biomass'],sep=',')
    for a,n in enumerate(step['numbers_at_start']):
        accounted=step['survivors'][a]+step['natural_deaths'][a]+sum(row[a] for row in step['catch_numbers'])
        assert math.isclose(accounted,n,rel_tol=1e-12,abs_tol=1e-9)
    assert math.isclose(sum(step['numbers_next'])+step['terminal_outflow'],
                        sum(step['survivors'])+recruitments[y],rel_tol=1e-12)
assert len(result['numbers'])==6 and initial==[1000,800,600,400,200,100]

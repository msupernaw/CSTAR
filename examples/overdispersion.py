"""PYTHONPATH=packages/python python3 examples/overdispersion.py (from root).
Polya urn overdispersed compositions; lengths cm, biomass grams, annual rates.
"""
import csv
import math
from pathlib import Path
import cstar as cs

ages=range(1,7);numbers=[1000,800,600,400,200,100];natural=[.2]*6
weights=[cs.length_weight(cs.von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
maturity=[cs.maturity_logistic95(a,3,5) for a in ages]
selectivity=[[cs.selectivity_logistic95(a,2,4) for a in ages],
             [cs.selectivity_double_normal(a,4,1.5,2) for a in ages]]
fishing=cs.fishing_mortality_at_age([.15,.1],selectivity)
with (Path(__file__).parent/'data/observation_draws.csv').open() as stream:draws=list(csv.DictReader(stream))
theta=10.0
print('year,dm_nll,multinomial_nll,effective_sample_size,variance_inflation')
for row in draws:
    step=cs.annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
    survey=cs.survey_index(numbers,step['total_mortality'],selectivity[0],weights,.5,.01,'biomass')
    p=cs.age_composition(survey['vulnerable_numbers_at_age']);counts=[0]*6
    # Polya urn: each draw reinforces its category; the final counts follow DM(theta*p).
    for j,u in enumerate(map(float,row['uniforms'].split('|'))):
        cumulative=0.0
        for a,prob in enumerate(p):
            cumulative+=(theta*prob+counts[a])/(theta+j)
            if u<cumulative or a==5:counts[a]+=1;break
    nll=cs.dirichlet_multinomial_nll(counts,p,theta)
    d=cs.dirichlet_multinomial_residuals(counts,p,theta)
    assert sum(counts)==200 and math.isfinite(nll)
    assert abs(d['effective_sample_size']-200*11/210)<1e-12
    assert all(map(math.isfinite,d['standardized_residuals']))
    print(','.join(map(str,[row['year'],nll,cs.multinomial_nll(counts,p),d['effective_sample_size'],d['variance_inflation']])))
    numbers=step['numbers_next']

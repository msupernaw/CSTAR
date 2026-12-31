"""PYTHONPATH=packages/python python3 examples/ageing_error.py (from root).
Ageing error and observed-bin aggregation; lengths cm, biomass grams, annual rates.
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
# Bias/SD vectors are illustrative calibrations for true ages 1..6 (last age is 6+).
error=cs.ageing_error_normal([a-.15 for a in ages],[.35+.07*a for a in ages],
                           [-math.inf,1.5,2.5,3.5,4.5,5.5,math.inf])
# Then combine assigned ages into observed bins 1,2,3,4+.
aggregation=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,0,1],[0,0,0,1]]
combined=cs.compose_ageing_error(error,aggregation)
print('year,predicted_4plus,observed_4plus,multinomial_nll,dm_nll_observed_scale')
for row in draws:
    step=cs.annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
    survey=cs.survey_index(numbers,step['total_mortality'],selectivity[0],weights,.5,.01,'biomass')
    vulnerable=survey['vulnerable_numbers_at_age'];p=cs.observed_age_composition(vulnerable,combined)
    mapped=cs.apply_ageing_error(vulnerable,combined)
    assert abs(sum(mapped)-sum(vulnerable))<1e-8
    sequential=cs.apply_ageing_error(cs.apply_ageing_error(vulnerable,error),aggregation)
    assert all(abs(a-b)<1e-9 for a,b in zip(mapped,sequential))
    counts=[0]*4
    for u in map(float,row['uniforms'].split('|')):
        cumulative=0
        for a,prob in enumerate(p):
            cumulative+=prob
            if u<cumulative or a==3:counts[a]+=1;break
    score=cs.multinomial_nll(counts,p)
    # Alternative model on observed bins; not a claim that ageing a latent DM remains DM.
    dm=cs.dirichlet_multinomial_nll(counts,p,10)
    assert sum(counts)==200 and math.isfinite(score) and math.isfinite(dm)
    print(','.join(map(str,[row['year'],p[-1],counts[-1]/200,score,dm])))
    numbers=step['numbers_next']

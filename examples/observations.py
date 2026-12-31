"""PYTHONPATH=packages/python python3 examples/observations.py (from root).
Shared synthetic observations; lengths cm, biomass grams, annual rates.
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
print('year,predicted_index,observed_lognormal,normal_nll,lognormal_nll,multinomial_nll')
for row in draws:
    step=cs.annual_population_step(numbers,natural,fishing,weights,maturity,500,.25,.5)
    survey=cs.survey_index(numbers,step['total_mortality'],selectivity[0],weights,.5,.01,'biomass')
    pred=survey['expected_index'];p=cs.age_composition(survey['vulnerable_numbers_at_age'])
    zn,zl=float(row['normal_z']),float(row['lognormal_z'])
    on=pred+.1*pred*zn;ol=pred*math.exp(-.2**2/2+.2*zl)
    counts=[0]*6
    for u in map(float,row['uniforms'].split('|')):
        cumulative=0
        for a,prob in enumerate(p):
            cumulative+=prob
            if u<cumulative or a==5:counts[a]+=1;break
    scores=[cs.normal_nll(on,pred,.1*pred),cs.lognormal_nll(ol,pred,.2),cs.multinomial_nll(counts,p)]
    assert sum(counts)==200 and all(map(math.isfinite,scores))
    assert abs(cs.normal_residual(on,pred,.1*pred)-zn)<1e-12
    assert abs(cs.lognormal_residual(ol,pred,.2)-zl)<1e-12
    assert cs.multinomial_residuals(counts,p)['sample_size']==200
    print(','.join(map(str,[row['year'],pred,ol,*scores])))
    numbers=step['numbers_next']

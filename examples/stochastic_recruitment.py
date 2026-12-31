"""PYTHONPATH=packages/python python3 examples/stochastic_recruitment.py
Supplied common innovations; recruitment enters at each next annual boundary.
"""
import csv
import math
from pathlib import Path
import cstar as cs


def run_stochastic_projection():
    with (Path(__file__).parent/'data/observation_draws.csv').open() as stream:z=[float(row['normal_z']) for row in csv.DictReader(stream)]
    baseline=[cs.constant_recruitment(500)]*len(z)
    ar=cs.stochastic_recruitment(baseline,z,.3,.6)
    independent=cs.stochastic_recruitment(baseline,z,.3)
    d=cs.recruitment_deviation_diagnostics(ar['path']['deviations'],.3,.6)
    assert all(abs(a-b)<1e-12 for a,b in zip(z,d['path']['standardized_innovations']))
    objective=cs.assemble_objective(['recruitment_process'],[d['total_nll']])
    assert math.isfinite(objective['total'])
    ages=range(1,7);initial=[1000,800,600,400,200,100]
    weights=[cs.length_weight(cs.von_bertalanffy(80,.2,0,a),.01,3) for a in ages]
    maturity=[cs.maturity_logistic95(a,3,5) for a in ages]
    selection=[[cs.selectivity_logistic95(a,2,4) for a in ages],
               [cs.selectivity_double_normal(a,4,1.5,2) for a in ages]]
    fishing=cs.fishing_mortality_at_age([.15,.1],selection)
    projection=cs.project_population(initial,[.2]*6,fishing,weights,maturity,ar['recruitment'],.25,.5)
    for i,step in enumerate(projection['years']):
        for a,n in enumerate(step['numbers_at_start']):
            assert abs(step['survivors'][a]+step['natural_deaths'][a]+sum(row[a] for row in step['catch_numbers'])-n)<1e-9+1e-12*n
        assert abs(sum(step['numbers_next'])+step['terminal_outflow']-sum(step['survivors'])-ar['recruitment'][i])<1e-9
        assert abs(step['numbers_next'][0]-ar['recruitment'][i])<1e-9
    return dict(ar=ar,independent=independent,diagnostics=d,objective=objective,projection=projection)


if __name__=='__main__':
    result=run_stochastic_projection()
    print('boundary_year,independent_recruits,ar1_recruits,ar1_log_variance,process_nll')
    for i,(ind,ar,v,nll) in enumerate(zip(result['independent']['recruitment'],result['ar']['recruitment'],result['ar']['path']['marginal_variances'],result['diagnostics']['nll_by_year'])):
        print(i+1,ind,ar,v,nll,sep=',')
    print(result['objective'])

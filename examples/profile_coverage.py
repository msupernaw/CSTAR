"""Frozen binomial counts and exact LR coverage; PYTHONPATH=packages/python python3 examples/profile_coverage.py."""
import csv
import math
from pathlib import Path
import cstar as cs

ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'

def rows(file):
    with (ROOT/file).open() as stream:return list(csv.DictReader(stream))

def run_profile_coverage(verbose=True):
    references={(r['scenario'],int(r['count'])):r for r in rows('profile_coverage_intervals_expected.csv')}
    frequencies={(r['scenario'],int(r['count'])):int(r['frequency']) for r in rows('profile_coverage_counts.csv')}
    expected={(r['scenario'],r['field']):float(r['expected']) for r in rows('profile_coverage_expected.csv')}
    cache={};summaries=[];callback_evaluations=0
    for scenario in rows('profile_coverage_scenarios.csv'):
        name=scenario['scenario'];n=int(scenario['sample_size']);p=float(scenario['true_probability']);replicates=int(scenario['replicates'])
        cutoff=float(scenario['cutoff']);tolerance=float(scenario['parameter_tolerance']);covered=0;masses=[];inside_masses=[];total=0
        for k in range(n+1):
            def objective(value):return cs.multinomial_nll([k,n-k],[value,1-value])
            baseline=objective(k/n);key=(n,k,cutoff,tolerance)
            if key not in cache:
                epsilon=2**-30;grid=sorted(set([0.,epsilon,k/n,1-epsilon,1.]))
                profile=cs.likelihood_profile(grid,[objective(x) for x in grid],[True]*len(grid),k/n,baseline)
                refined=cs.refine_profile_interval(profile,lambda x:dict(nll=objective(x),accepted=True),cutoff,tolerance,100)
                assert refined['profile']['usable'] and refined['sampled_components']==1 and refined['evaluations']<=100
                endpoints=[]
                for side,boundary in [('lower',0.),('upper',1.)]:
                    endpoint=refined[side]
                    if endpoint is None:
                        # The closed LR set includes this support endpoint, not an extrapolated root.
                        assert refined[side+'_status']=='grid_limit'
                        assert math.isfinite(objective(boundary)) and objective(boundary)-baseline<=cutoff
                        endpoint=boundary
                    else:
                        a,b=refined[side+'_bracket'];assert b-a<=tolerance
                    endpoints.append(endpoint)
                cache[key]=endpoints;callback_evaluations+=refined['evaluations']
            lower,upper=cache[key];reference=references[name,k]
            assert abs(lower-float(reference['lower']))<=tolerance/2+1e-12
            assert abs(upper-float(reference['upper']))<=tolerance/2+1e-12
            cost=objective(p);delta=cost-baseline;lr_inside=delta<=cutoff;inside=lower<=p<=upper
            assert inside==lr_inside==(reference['covers_true']=='true')
            assert abs(delta-float(reference['delta_at_true']))<1e-9
            assert abs(-cost-float(reference['log_probability_mass']))<1e-9
            mass=math.exp(-cost);masses.append(mass)
            if inside:inside_masses.append(mass)
            frequency=frequencies[name,k];assert frequency>=0
            covered+=frequency*inside;total+=frequency
        assert total==replicates
        exact=math.fsum(inside_masses);observed=covered/replicates
        values=dict(covered_replicates=covered,observed_coverage=observed,exact_coverage=exact,
                    mc_standard_error=math.sqrt(exact*(1-exact)/replicates),nominal_coverage=.95,probability_mass_sum=math.fsum(masses))
        assert abs(values['probability_mass_sum']-1)<1e-12
        for field,value in values.items():assert abs(value-expected[name,field])<1e-11,(name,field,value,expected[name,field])
        summaries.append(dict(scenario=name,**values))
        if verbose:print(f"{name}: observed={observed:.6f}, exact={exact:.9f}, MC_SE={values['mc_standard_error']:.6f}, nominal=0.95")
    assert len(cache)==122
    if verbose:print('distinct intervals',len(cache),'callback evaluations',callback_evaluations)
    return dict(summaries=summaries,distinct_intervals=len(cache),callback_evaluations=callback_evaluations)

if __name__=='__main__':run_profile_coverage()

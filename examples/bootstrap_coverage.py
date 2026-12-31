"""Parametric binomial bootstrap: supplied counts, closed-form refits, no optimizer dependencies."""
import csv
import math
from pathlib import Path
import cstar as cs
ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
METHODS=('percentile','basic')
GUARD=1e-12  # Closed-boundary roundoff guard, checked against independent exact decisions.
def rows(file):
    with (ROOT/file).open() as stream:return list(csv.DictReader(stream))
def covers(p,bounds):return bounds[0]-GUARD<=p<=bounds[1]+GUARD

def fitted_probability(n,k):
    point=k/n;cost=cs.multinomial_nll([k,n-k],[point,1-point])
    gradient=n if k==0 else -n if k==n else -k/point+(n-k)/(1-point)
    qualified=math.isfinite(cost) and cs.box_gradient_diagnostics([point],[gradient],[0],[1],1e-8)['stationary']
    return point,qualified

def run_bootstrap_coverage(verbose=True):
    draws={}
    for r in rows('bootstrap_binomial_draws.csv'):draws.setdefault((int(r['sample_size']),int(r['observed_count'])),[]).append((int(r['bootstrap_count']),int(r['frequency'])))
    references={(int(r['sample_size']),int(r['observed_count']),r['method']):r for r in rows('bootstrap_binomial_expected.csv')}
    decisions={(r['scenario'],int(r['count']),r['method']):r for r in rows('bootstrap_coverage_membership.csv')}
    expected={(r['scenario'],r['method'],r['field']):float(r['expected']) for r in rows('bootstrap_coverage_expected.csv')}
    outer={(r['scenario'],int(r['count'])):int(r['frequency']) for r in rows('profile_coverage_counts.csv')}
    cache={};attempted=failed=0
    for meta in rows('bootstrap_binomial_meta.csv'):
        n=int(meta['sample_size']);k=int(meta['observed_count']);b=int(meta['bootstrap_replicates']);level=float(meta['confidence']);point,ok=fitted_probability(n,k);assert ok
        estimates=[];flags=[]
        for j,frequency in draws[n,k]:
            value,accepted=fitted_probability(n,j);assert frequency>0
            estimates.extend([value]*frequency);flags.extend([accepted]*frequency)
        assert len(estimates)==b
        # Limiting parametric bootstrap law is Binomial(n, point), not the generating true p.
        masses=[math.exp(-cs.multinomial_nll([j,n-j],[point,1-point])) for j in range(n+1)]
        assert abs(math.fsum(masses)-1)<1e-12
        assert abs(math.fsum(j/n*w for j,w in enumerate(masses))-point)<1e-12
        assert abs(math.fsum(w*(j/n-point)**2 for j,w in enumerate(masses))-point*(1-point)/n)<1e-12
        tail=(1-level)/2
        ideal_lower=next(j/n for j in range(n+1) if math.fsum(masses[:j+1])>=tail)
        ideal_upper=next(j/n for j in range(n+1) if math.fsum(masses[:j+1])>=1-tail)
        reports={}
        for method in METHODS:
            report=cs.bootstrap_interval(point,estimates,flags,level,method);assert report['status']=='ok' and report['successful']==b and report['failed']==0
            ideal=[ideal_lower,ideal_upper] if method=='percentile' else [point+(point-ideal_upper),point+(point-ideal_lower)]
            reference=references[n,k,method]
            for field in ('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper'):
                assert abs(report[field]-float(reference[field]))<1e-11,(n,k,method,field)
            assert all(abs(x-float(reference[field]))<1e-11 for x,field in zip(ideal,('limiting_lower','limiting_upper')))
            reports[method]=(report,ideal)
        cache[n,k]=reports;attempted+=b;failed+=b-sum(flags)
    summaries=[]
    for scenario in rows('profile_coverage_scenarios.csv'):
        name=scenario['scenario'];n=int(scenario['sample_size']);p=float(scenario['true_probability']);reps=int(scenario['replicates']);cutoff=float(scenario['cutoff'])
        for method in METHODS:
            covered=lr_count=total=0;mass_inside=[];ideal_inside=[];lr_inside_mass=[];weighted_bias=[]
            for k in range(n+1):
                report,ideal=cache[n,k][method];inside=covers(p,[report['lower'],report['upper']]);limit_inside=covers(p,ideal);reference=decisions[name,k,method]
                assert inside==(reference['covers_finite']=='true') and limit_inside==(reference['covers_limiting']=='true')
                frequency=outer[name,k];cost=cs.multinomial_nll([k,n-k],[p,1-p]);mass=math.exp(-cost)
                mle_cost=cs.multinomial_nll([k,n-k],[k/n,1-k/n]);lr_inside=cost-mle_cost<=cutoff
                covered+=frequency*inside;lr_count+=frequency*lr_inside;total+=frequency
                if inside:mass_inside.append(mass)
                if limit_inside:ideal_inside.append(mass)
                if lr_inside:lr_inside_mass.append(mass)
                weighted_bias.append(frequency*report['bias']/reps)
            assert total==reps
            exact=math.fsum(mass_inside)
            values=dict(covered_replicates=covered,observed_coverage=covered/reps,conditional_coverage=exact,limiting_coverage=math.fsum(ideal_inside),
                        outer_mc_standard_error=math.sqrt(exact*(1-exact)/reps),mean_estimated_bias=math.fsum(weighted_bias),
                        lr_observed_coverage=lr_count/reps,lr_exact_coverage=math.fsum(lr_inside_mass),bootstrap_failed_fits=failed)
            for field,value in values.items():assert abs(value-expected[name,method,field])<1e-11,(name,method,field)
            summaries.append(dict(scenario=name,method=method,**values))
            if verbose:print(f"{name} {method}: observed={values['observed_coverage']:.6f}, fixed-B={exact:.9f}, limiting={values['limiting_coverage']:.9f}, LR={values['lr_exact_coverage']:.9f}, outer_MC_SE={values['outer_mc_standard_error']:.6f}")
    # Injected failure-accounting demonstration; never used in the coverage estimates.
    original=cache[20,1]['percentile'][0];damaged=original['replicate_estimates'][:];flags=original['accepted'][:];damaged[0]=math.nan;flags[0]=False
    partial=cs.bootstrap_interval(original['estimate'],damaged,flags)
    absent=cs.bootstrap_interval(original['estimate'],[math.nan]*len(flags),[False]*len(flags))
    assert partial['status']=='partial' and partial['failed']==1 and partial['successful']==len(flags)-1
    assert absent['status']=='insufficient_success' and absent['lower'] is None and absent['successful']==0
    assert len(cache)==122 and attempted==122*1999 and failed==0
    if verbose:print('bootstrap attempts',attempted,'failed',failed,'injected failure status',partial['status'])
    return dict(summaries=summaries,datasets=len(cache),attempted=attempted,failed=failed,failure_demo=partial,insufficient_demo=absent)

if __name__=='__main__':run_bootstrap_coverage()

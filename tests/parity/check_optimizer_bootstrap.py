"""Read optional backend reports without importing any optimizer or CSTAR package."""
import argparse
import csv
import itertools
import math
from pathlib import Path
import statistics
ROOT=Path(__file__).resolve().parents[2]
NAMES=('catchability','midpoint','mortality')
TOLERANCES=(2e-7,2e-5,2e-5)
LOWER=(-7,-3,-4);UPPER=(-1,3,0)

def rows(path):
    with path.open(newline='') as stream:return list(csv.DictReader(stream))
def boolean(value):
    assert value.lower() in ('true','false')
    return value.lower()=='true'
def close(a,b,tol=1e-8):assert math.isfinite(a) and math.isfinite(b) and abs(a-b)<=tol,(a,b)
def selection(m):return [1/(1+math.exp(-math.log(3)*(age-m))) for age in (2,4)]
def score(parameters,data):
    q,m,mort=parameters;s=selection(m);p=.1+.8*s[0]/sum(s);terms=[]
    for t,y,sd,k,n in data:
        predicted=q*100*sum(s)*math.exp(-mort*t)
        terms.append(.5*((y-predicted)/sd)**2+math.log(sd)+.5*math.log(2*math.pi))
        terms.append(-math.lgamma(n+1)+math.lgamma(k+1)+math.lgamma(n-k+1)-k*math.log(p)-(n-k)*math.log1p(-p))
    return math.fsum(terms)
def summary(point,values,confidence,method):
    ordered=sorted(values);h=(len(values)-1)*((1-confidence)/2);i=math.floor(h);f=h-i
    lo=(1-f)*ordered[i]+f*ordered[i+1];hi=(1-f)*ordered[-1-i]+f*ordered[-2-i]
    if method=='basic':lo,hi=point+(point-hi),point+(point-lo)
    mean=statistics.mean(values);sd=statistics.stdev(values)
    return dict(bootstrap_mean=mean,bias=mean-point,standard_error=sd,bias_mc_standard_error=sd/math.sqrt(len(values)),lower=lo,upper=hi)

def check(report_dir,fixtures,providers):
    settings=rows(fixtures/'optimizer_bootstrap_settings.csv')[0];b=int(settings['replicates']);gtol=float(settings['gradient_tolerance']);confidence=float(settings['confidence'])
    oracle={int(r['replicate']):r for r in rows(fixtures/'optimizer_bootstrap_fit_expected.csv')}
    bound=rows(fixtures/'optimizer_bootstrap_bound_expected.csv')[0];design=rows(fixtures/'optimizer_recovery.csv');draws=rows(fixtures/'optimizer_bootstrap_data.csv')
    all_reports={};comparison=[]
    for provider in providers:
        records=rows(report_dir/f'bootstrap-{provider}.csv');assert len(records)==b+3
        source=[r for r in records if r['kind']=='reference'];assert len(source)==1
        assert boolean(source[0]['accepted']) and boolean(source[0]['raw_gradient_converged'])
        anchor=[float(source[0][name]) for name in NAMES];s=selection(anchor[1]);p=.1+.8*s[0]/sum(s)
        data={}
        for r in draws:
            index=int(r['replicate']);d=design[int(r['survey'])-1];n=int(float(d['count_1'])+float(d['count_2']));u=float(r['composition_uniform']);mass=(1-p)**n;cdf=mass;k=0
            while u>cdf and k<n:k+=1;mass*=(n-k+1)/k*p/(1-p);cdf+=mass
            t=float(d['time']);sd=float(d['sd']);y=anchor[0]*100*sum(s)*math.exp(-anchor[2]*t)+sd*float(r['normal_z'])
            close(y,float(r['expected_index']),1e-6);assert k==int(r['count_1']) and n-k==int(r['count_2'])
            data.setdefault(index,[]).append((t,y,sd,k,n))
        bootstrap={int(r['replicate']):r for r in records if r['kind']=='bootstrap'};assert set(bootstrap)==set(range(1,b+1))
        original=[(float(r['time']),float(r['observed_index']),float(r['sd']),int(r['count_1']),int(float(r['count_1'])+float(r['count_2']))) for r in design]
        stress_data=[(t,2.,sd,k,n) for t,y,sd,k,n in original]
        for r in records:
            accepted=boolean(r['accepted']);consistent=boolean(r['objective_consistent']);g=[float(r[k]) for k in ('gradient_log_catchability','gradient_midpoint_coordinate','gradient_log_mortality')]
            norm=max(map(abs,g));close(norm,float(r['gradient_inf_norm']),1e-8)
            u=[float(r[k]) for k in ('log_catchability','midpoint_coordinate','log_mortality')];assert all(l<=x<=h for x,l,h in zip(u,LOWER,UPPER))
            residual=[min(v,0.) if x==l else max(v,0.) if x==h else v for x,v,l,h in zip(u,g,LOWER,UPPER)]
            close(max(map(abs,residual)),float(r['kkt_inf_norm']),1e-8)
            assert accepted==(r['backend_status']=='converged' and consistent and max(map(abs,residual))<=gtol)
            assert boolean(r['raw_gradient_converged'])==(r['backend_status']=='converged' and consistent and norm<=gtol)
            assert boolean(r['active_bounds'])==any(x==l or x==h for x,l,h in zip(u,LOWER,UPPER))
            parameters=[float(r[name]) for name in NAMES];decoded=[math.exp(u[0]),.5+5/(1+math.exp(-u[1])),math.exp(u[2])]
            for x,y in zip(parameters,decoded):close(x,y,1e-11)
            objective=float(r['objective']);reported=float(r['reported_objective']);assert consistent==(math.isfinite(reported) and abs(objective-reported)<=1e-8*max(1,abs(objective),abs(reported)))
            components=[part.split('=',1) for part in r['objective_components'].split('|')];assert len(components)==10 and len({k for k,v in components})==10
            close(math.fsum(float(v) for k,v in components),objective,1e-8)
            assert r['message'] and r['optimizer'] and int(r['iterations'])>=-1 and int(r['evaluations'])>=-1
            kind=r['kind'];i=int(r['replicate']);observations=original if kind=='reference' else stress_data if kind=='boundary_stress' else data[i]
            close(score(parameters,observations),objective,1e-8)
            if kind=='bootstrap' and accepted:
                for j,name in enumerate(NAMES):close(parameters[j],float(oracle[i][name]),TOLERANCES[j])
            elif kind=='limited_replay':assert not accepted and r['backend_status'] in ('iteration_limit','evaluation_limit')
            elif kind=='boundary_stress':
                assert accepted and boolean(r['active_bounds']) and not boolean(r['raw_gradient_converged'])
                for j,name in enumerate(NAMES):close(parameters[j],float(bound[name]),TOLERANCES[j])
        assert sum(r['kind']=='limited_replay' for r in records)==sum(r['kind']=='boundary_stress' for r in records)==1
        accepted_ids=[i for i,r in bootstrap.items() if boolean(r['accepted'])];assert len(accepted_ids)>=2
        for j,name in enumerate(NAMES):
            for method in ('percentile','basic'):
                actual=summary(anchor[j],[float(bootstrap[i][name]) for i in accepted_ids],confidence,method)
                expected=summary(anchor[j],[float(oracle[i][name]) for i in accepted_ids],confidence,method)
                for field in actual:close(actual[field],expected[field],2*TOLERANCES[j])
                comparison.append(dict(provider=provider,parameter=name,method=method,attempted=b,successful=len(accepted_ids),failed=b-len(accepted_ids),**actual))
        all_reports[provider]=bootstrap
        print(provider,'accepted',len(accepted_ids),'of',b,'full reports, objective reconstruction, bound stress and limited replay passed')
    for a,b_provider in itertools.combinations(providers,2):
        common=[i for i in all_reports[a] if boolean(all_reports[a][i]['accepted']) and boolean(all_reports[b_provider][i]['accepted'])];assert len(common)>=2
        for i in common:
            for j,name in enumerate(NAMES):close(float(all_reports[a][i][name]),float(all_reports[b_provider][i][name]),2*TOLERANCES[j])
    output=report_dir/'bootstrap-comparison.csv'
    with output.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(comparison[0]));writer.writeheader();writer.writerows(comparison)
    print('Comparison summaries:',output)
    return comparison

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--providers',nargs='+',choices=['python','r','julia','cpp'],default=['python','r','julia','cpp']);parser.add_argument('--report-dir',type=Path,default=ROOT/'build/examples');parser.add_argument('--fixtures',type=Path,default=ROOT/'tests/fixtures');args=parser.parse_args()
    check(args.report_dir,args.fixtures,args.providers)

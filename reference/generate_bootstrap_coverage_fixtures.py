"""Frozen parametric bootstrap counts, weighted quantiles and exact outer coverage."""
import csv, math, random
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
B=1999
CONFIDENCE=.95

def read(file):
 with (ROOT/file).open() as f:return list(csv.DictReader(f))
def write(file,header,rows):
 with (ROOT/file).open('w') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(rows)
def pmf(n,k,p):
 if p==0:return D(k==0)
 if p==1:return D(k==n)
 return D(math.comb(n,k))*p**k*(1-p)**(n-k)
def inside(p,bounds):return bounds[0]<=p<=bounds[1]

def main():
 meta=[];draws=[];expected=[];summaries=[];membership=[];finite={};limiting={};stats={}
 outer={(r['scenario'],int(r['count'])):int(r['frequency']) for r in read('profile_coverage_counts.csv')}
 lr={(r['scenario'],r['field']):D(r['expected']) for r in read('profile_coverage_expected.csv')}
 with localcontext() as ctx:
  ctx.prec=100;tail=(1-D.from_float(CONFIDENCE))/2
  for n in (20,100):
   for k in range(n+1):
    point=D(k)/n;seed=20270101+1000*n+k;rng=random.Random(seed);frequency=[0]*(n+1)
    for _ in range(B):frequency[sum(rng.random()<float(point) for _ in range(n))]+=1
    meta.append([n,k,B,seed,repr(CONFIDENCE)]);draws.extend([n,k,j,f] for j,f in enumerate(frequency) if f)
    # Weighted order statistics avoid replaying the core sorting/interpolation implementation.
    def order(rank):
     cumulative=0
     for j,f in enumerate(frequency):
      cumulative+=f
      if cumulative>rank:return D(j)/n
     raise AssertionError('order statistic outside sample')
    h=(B-1)*tail;i=int(h);fraction=h-i
    low=order(i)*(1-fraction)+order(i+1)*fraction
    high=order(B-1-i)*(1-fraction)+order(B-2-i)*fraction
    mean=sum(D(f)*j/n for j,f in enumerate(frequency))/B
    sd=(sum(D(f)*(D(j)/n-mean)**2 for j,f in enumerate(frequency))/(B-1)).sqrt()
    stats[n,k]=(mean,mean-point,sd,sd/D(B).sqrt())
    cumulative=D(0);qlo=qhi=None
    for j in range(n+1):
     cumulative+=pmf(n,j,point)
     if qlo is None and cumulative>=tail:qlo=D(j)/n
     if qhi is None and cumulative>=1-tail:qhi=D(j)/n
    assert qlo is not None and qhi is not None
    for method in ('percentile','basic'):
     bounds=(low,high) if method=='percentile' else (2*point-high,2*point-low)
     ideal=(qlo,qhi) if method=='percentile' else (2*point-qhi,2*point-qlo)
     finite[n,k,method]=bounds;limiting[n,k,method]=ideal
     expected.append([n,k,method,*[repr(float(v)) for v in (*stats[n,k],*bounds,*ideal)]])
  for scenario in read('profile_coverage_scenarios.csv'):
   name=scenario['scenario'];n=int(scenario['sample_size']);p=D(scenario['true_probability']);replicates=int(scenario['replicates'])
   for method in ('percentile','basic'):
    covered=0;exact=D(0);ideal_coverage=D(0);mean_bias=D(0)
    for k in range(n+1):
     covers=inside(p,finite[n,k,method]);ideal_covers=inside(p,limiting[n,k,method]);f=outer[name,k];mass=pmf(n,k,p)
     if covers:covered+=f;exact+=mass
     if ideal_covers:ideal_coverage+=mass
     mean_bias+=f*stats[n,k][1]/replicates
     # Closed-boundary decisions tolerate only roundoff, not genuinely distinct endpoints.
     for bounds in (finite[n,k,method],limiting[n,k,method]):
      for value in bounds:assert p==value or abs(p-value)>D('1e-8')
     membership.append([name,k,method,str(covers).lower(),str(ideal_covers).lower()])
    values=dict(covered_replicates=covered,observed_coverage=D(covered)/replicates,conditional_coverage=exact,
                limiting_coverage=ideal_coverage,outer_mc_standard_error=(exact*(1-exact)/replicates).sqrt(),
                mean_estimated_bias=mean_bias,lr_observed_coverage=lr[name,'observed_coverage'],lr_exact_coverage=lr[name,'exact_coverage'],
                bootstrap_failed_fits=0)
    summaries.extend([name,method,key,repr(float(value))] for key,value in values.items())
    print(name,method,'finite-B',float(exact),'limiting',float(ideal_coverage),'observed',float(values['observed_coverage']))
 write('bootstrap_binomial_meta.csv',['sample_size','observed_count','bootstrap_replicates','seed','confidence'],meta)
 write('bootstrap_binomial_draws.csv',['sample_size','observed_count','bootstrap_count','frequency'],draws)
 write('bootstrap_binomial_expected.csv',['sample_size','observed_count','method','bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper','limiting_lower','limiting_upper'],expected)
 write('bootstrap_coverage_membership.csv',['scenario','count','method','covers_finite','covers_limiting'],membership)
 write('bootstrap_coverage_expected.csv',['scenario','method','field','expected'],summaries)
 print(len(meta),'observed datasets;',len(draws),'nonzero histogram cells;',len(expected),'method reports;',len(membership),'coverage decisions')
if __name__=='__main__':main()

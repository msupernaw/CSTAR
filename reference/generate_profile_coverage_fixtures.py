"""Exact binomial LR coverage and reproducible supplied-count simulations (stdlib only)."""
import csv, math, random
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
CUTOFF=1.920729410347062
TOLERANCE=1e-7
REPLICATES=10000

def delta(n,k,p):
 if p==0:return D(0) if k==0 else D('Infinity')
 if p==1:return D(0) if k==n else D('Infinity')
 return (D(k)*(D(k)/n/p).ln() if k else D(0))+(D(n-k)*(D(n-k)/n/(1-p)).ln() if k<n else D(0))

def root(n,k,lower,cutoff):
 if lower and k==0:return D(0)
 if not lower and k==n:return D(1)
 mle=D(k)/n;lo,hi=(D(0),mle) if lower else (mle,D(1))
 for _ in range(150):
  mid=(lo+hi)/2;inside=delta(n,k,mid)<=cutoff
  if inside==lower:hi=mid
  else:lo=mid
 return (lo+hi)/2

def write(file,header,rows):
 with (ROOT/file).open('w') as stream:
  writer=csv.writer(stream,lineterminator='\n');writer.writerow(header);writer.writerows(rows)

def main():
 scenarios=[];counts=[];intervals=[];summaries=[];cache={}
 with localcontext() as ctx:
  ctx.prec=100;cutoff=D.from_float(CUTOFF)
  for index,(n,probability) in enumerate((n,p) for n in (20,100) for p in ('0.05','0.3','0.5')):
   name=f'n{n}_p{probability}';p=D(probability);seed=20261231+index;rng=random.Random(seed);frequencies=[0]*(n+1)
   for _ in range(REPLICATES):frequencies[sum(rng.random()<float(p) for _ in range(n))]+=1
   scenarios.append([name,n,probability,REPLICATES,seed,repr(CUTOFF),repr(TOLERANCE)])
   covered=0;exact=D(0);mass_sum=D(0)
   for k in range(n+1):
    if (n,k) not in cache:cache[n,k]=(root(n,k,True,cutoff),root(n,k,False,cutoff))
    lo,hi=cache[n,k];d=delta(n,k,p);inside=d<=cutoff
    mass=D(math.comb(n,k))*p**k*(1-p)**(n-k);mass_sum+=mass
    if inside:covered+=frequencies[k];exact+=mass
    counts.append([name,k,frequencies[k]])
    intervals.append([name,k,repr(float(lo)),repr(float(hi)),str(inside).lower(),repr(float(d)),repr(float(mass.ln()))])
   values=dict(covered_replicates=covered,observed_coverage=D(covered)/REPLICATES,exact_coverage=exact,mc_standard_error=(exact*(1-exact)/REPLICATES).sqrt(),nominal_coverage=D('.95'),probability_mass_sum=mass_sum)
   summaries.extend([name,field,repr(float(value))] for field,value in values.items())
   print(name,'observed',float(values['observed_coverage']),'exact',float(exact),'MC SE',float(values['mc_standard_error']))
 write('profile_coverage_scenarios.csv',['scenario','sample_size','true_probability','replicates','seed','cutoff','parameter_tolerance'],scenarios)
 write('profile_coverage_counts.csv',['scenario','count','frequency'],counts)
 write('profile_coverage_intervals_expected.csv',['scenario','count','lower','upper','covers_true','delta_at_true','log_probability_mass'],intervals)
 write('profile_coverage_expected.csv',['scenario','field','expected'],summaries)
 print(f'{len(scenarios)} scenarios, {len(intervals)} count cases, {len(cache)} distinct intervals, {len(summaries)} summary fields')
if __name__=='__main__':main()

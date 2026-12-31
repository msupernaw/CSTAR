"""Independent Decimal sample statistics and symmetric type-7 quantile references."""
import csv, math
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'

def enc(v):
 if v is None:return '~'
 if isinstance(v,(list,tuple)):return '|'.join(enc(x) for x in v) if v else '~'
 if isinstance(v,bool):return str(v).lower()
 if isinstance(v,str):return v
 return repr(float(v))
def dec(v):return D.from_float(float(v))
def main():
 cases=[];expected=[]
 def add(name,point,values,accepted=None,confidence=.95,method='percentile',error=False):
  accepted=[True]*len(values) if accepted is None else accepted
  cases.append([name,point,values,accepted,confidence,method,'error' if error else 'ok' if all(accepted) and sum(accepted)>=2 else 'partial' if sum(accepted)>=2 else 'insufficient_success'])
  if error:return
  x=[dec(v) for v,a in zip(values,accepted) if a];n=len(x);mean=sum(x)/n if n else None
  bias=mean-dec(point) if n else None;sd=(sum((v-mean)**2 for v in x)/(n-1)).sqrt() if n>=2 else None
  lower=upper=None
  if n>=2:
   ordered=sorted(x);h=(n-1)*(1-dec(confidence))/2;i=int(h);fraction=h-i
   def q(sequence):return sequence[i]*(1-fraction)+sequence[i+1]*fraction
   lower=q(ordered);upper=q(ordered[::-1])
   if method=='basic':lower,upper=2*dec(point)-upper,2*dec(point)-lower
  fields=dict(estimate=dec(point),replicate_estimates=list(map(dec,values)),accepted=accepted,successful_estimates=x,
              attempted=len(values),successful=n,failed=len(values)-n,confidence=dec(confidence),method=method,
              bootstrap_mean=mean,bias=bias,standard_error=sd,bias_mc_standard_error=sd/D(n).sqrt() if n>=2 else None,
              lower=lower,upper=upper,status=cases[-1][-1],usable=n>=2)
  expected.extend([name,k,v] for k,v in fields.items())
 with localcontext() as ctx:
  ctx.prec=800
  add('symmetric',3,[1,2,3,4,5]);add('symmetric_basic',3,[1,2,3,4,5],method='basic')
  add('skew',1,[0,0,1,4,10]);add('unclipped_basic',1,[0,0,1,4,10],method='basic')
  add('level50',1.5,[0,1,2,3],confidence=.5);add('two',2,[1,3])
  add('degenerate_zero',0,[0,0,0]);add('degenerate_other',.7,[.7,.7,.7])
  add('single',1,[2]);add('single_partial',1,[math.nan,2],[False,True])
  add('all_failed',1,[math.nan,99],[False,False])
  add('partial',1,[math.nan,-999,0,1,3],[False,False,True,True,True])
  add('partial_basic',1,[math.nan,-999,0,1,3],[False,False,True,True,True],method='basic')
  add('rejected_outlier',2,[1,2,3,1e308],[True,True,True,False])
  add('mixed_scale_cancellation',0,[-1e308,1e308,1e-300]);add('large',0,[-1e308,1e308]);add('tiny',0,[-1e-300,1e-300])
  add('large_basic_degenerate',1e308,[1e308,1e308],method='basic')
  for name,point,values,flags,confidence,method in [
   ('empty',0,[],[],.95,'percentile'),('mismatch',0,[1,2],[True],.95,'percentile'),
   ('nan_accepted',0,[math.nan,1],[True,True],.95,'percentile'),('infinite_rejected',0,[math.inf,1],[False,True],.95,'percentile'),
   ('negative_infinite',0,[-math.inf,1],[False,True],.95,'percentile'),('nan_point',math.nan,[0,1],[True,True],.95,'percentile'),
   ('zero_confidence',0,[0,1],[True,True],0,'percentile'),('one_confidence',0,[0,1],[True,True],1,'percentile'),
   ('nan_confidence',0,[0,1],[True,True],math.nan,'percentile'),('bad_method',0,[0,1],[True,True],.95,'normal'),
   ('bias_overflow',-1e308,[1e308,1e308],[True,True],.95,'percentile'),('sd_overflow',0,[-1.7e308,1.7e308],[True,True],.95,'percentile'),
   ('basic_overflow',1e308,[0,0],[True,True],.95,'basic')]:add(name,point,values,flags,confidence,method,error=True)
 for file,header,rows in [('bootstrap_cases.csv',['case','estimate','replicate_estimates','accepted','confidence','method','expected_status'],cases),('bootstrap_expected.csv',['case','field','expected'],expected)]:
  with (ROOT/file).open('w') as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(v) for v in row] for row in rows])
 print(len(cases),'cases;',len(expected),'expected fields')
if __name__=='__main__':main()

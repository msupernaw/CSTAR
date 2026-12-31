"""Declared dyadic brackets/call sequences; exact Decimal costs, no production imports."""
import csv, math
from decimal import Decimal as D, localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'tests'/'fixtures'

def enc(x):
 if isinstance(x,(tuple,list)):return '|'.join(enc(v) for v in x) if x else '~'
 if x is None:return '~'
 if isinstance(x,bool):return str(x).lower()
 if isinstance(x,str):return x
 return repr(float(x))
def cost(mode,x):
 x=D.from_float(float(x))
 if mode=='plateau':return abs(x) if abs(x)<=1 else D(1) if abs(x)<=2 else abs(x)-1,True
 if mode=='better_lower' and x==-1 or mode=='better_upper' and x==1:return D(-1),True
 if mode=='infinite_lower' and x==-1:return D('Infinity'),True
 if mode=='roundoff_lower' and x==-1:return -D.from_float(5e-9),True
 accepted=not (mode=='reject_lower' and x==-1 or mode=='reject_upper' and x==1 or mode=='reject_later_upper' and x==D('.75'))
 return x*x-(100 if mode=='negative_offset' else 0),accepted

def main():
 cases=[];expected=[]
 def add(name,mode='quadratic',grid=None,nll=None,flags=None,base=0,cut=.5,tol=.125,budget=100,
         lower=-.6875,upper=.6875,ls='converged',us='converged',lb=(-.75,-.625),ub=(.625,.75),
         left=(-1,-.5,-.75,-.625),right=(1,.5,.75,.625),status=None,error=False):
  grid=[-2,0,2] if grid is None else grid;nll=[4,0,4] if nll is None else nll;flags=[True]*len(grid) if flags is None else flags
  cases.append([name,mode,grid,nll,flags,0,base,1e-8,cut,tol,budget,'error' if error else status or ('complete' if lower is not None and upper is not None else 'incomplete')])
  if error:return
  samples=list(left)+list(right);points=[(D.from_float(float(x)),D.from_float(float(v)),a) for x,v,a in zip(grid,nll,flags)]
  points.extend((D.from_float(float(x)),*cost(mode,x)) for x in samples);points.sort()
  xs,ys,accepted=map(list,zip(*points));b=D.from_float(float(base));nt=D.from_float(1e-8)
  valid=[a and y.is_finite() for y,a in zip(ys,accepted)];delta=[max(D(0),y-b) if a else D('Infinity') for y,a in zip(ys,valid)]
  anchor=xs.index(D(0));anchor_ok=valid[anchor] and abs(ys[anchor]-b)<=nt
  if anchor_ok:delta[anchor]=D(0)
  pstatus='invalid_anchor' if not anchor_ok else 'better_minimum' if any(a and y-b < -nt for y,a in zip(ys,valid)) else 'ok'
  fields=dict(grid=xs,nll=ys,accepted=accepted,valid=valid,delta_nll=delta,reference_parameter=0,reference_nll=base,nll_tolerance=1e-8,status=pstatus,usable=pstatus=='ok',failed_points=len(xs)-sum(valid),accepted_points=sum(valid))
  expected.extend([name,'profile.'+k,v] for k,v in fields.items())
  inside=[a and d<=D.from_float(float(cut)) for a,d in zip(valid,delta)]
  components=sum(v and (i==0 or not inside[i-1]) for i,v in enumerate(inside)) if pstatus=='ok' else 0
  complete=lower is not None and upper is not None
  result=dict(cutoff=cut,parameter_tolerance=tol,max_evaluations=budget,evaluations=len(samples),lower_evaluations=len(left),upper_evaluations=len(right),lower=lower,upper=upper,lower_status=ls,upper_status=us,lower_bracket=lb,upper_bracket=ub,complete=complete,status=status or ('complete' if complete else 'incomplete'),sampled_components=components,callback_parameters=samples)
  expected.extend([name,k,v] for k,v in result.items())
 with localcontext() as ctx:
  ctx.prec=800
  add('quadratic')
  add('negative_offset',mode='negative_offset',nll=[-96,-100,-96],base=-100)
  add('coarse_tolerance',tol=.25,lower=-.625,upper=.625,lb=(-.75,-.5),ub=(.5,.75),left=(-1,-.5,-.75),right=(1,.5,.75))
  add('no_calls_needed',tol=2,lower=-1,upper=1,lb=(-2,0),ub=(0,2),left=(),right=(),budget=0)
  add('zero_budget',budget=0,lower=None,upper=None,ls='evaluation_limit',us='evaluation_limit',lb=(-2,0),ub=(0,2),left=(),right=())
  add('one_call',budget=1,lower=None,upper=None,ls='evaluation_limit',us='evaluation_limit',lb=(-1,0),ub=(0,2),left=(-1,),right=())
  add('left_only_budget',budget=4,upper=None,us='evaluation_limit',ub=(0,2),right=())
  add('partial_right_budget',budget=5,upper=None,us='evaluation_limit',ub=(0,1),right=(1,))
  add('rejected_lower',mode='reject_lower',lower=None,ls='failed_refit',lb=(-2,0),left=(-1,))
  add('infinite_lower',mode='infinite_lower',lower=None,ls='failed_refit',lb=(-2,0),left=(-1,))
  add('rejected_upper',mode='reject_upper',upper=None,us='failed_refit',ub=(0,2),right=(1,))
  add('rejected_later_upper',mode='reject_later_upper',upper=None,us='failed_refit',ub=(.5,1),right=(1,.5,.75))
  add('better_lower',mode='better_lower',lower=None,upper=None,ls='better_minimum',us='better_minimum',lb=(-2,0),ub=(0,2),left=(-1,),right=(),status='better_minimum')
  add('better_upper_clears_lower',mode='better_upper',lower=None,upper=None,ls='better_minimum',us='better_minimum',ub=(0,2),right=(1,),status='better_minimum')
  add('roundoff_inside',mode='roundoff_lower',budget=1,lower=None,upper=None,ls='evaluation_limit',us='evaluation_limit',lb=(-2,-1),ub=(0,2),left=(-1,),right=())
  plateau=(1.5,2.25,1.875,2.0625,1.96875)
  add('threshold_plateau',mode='plateau',grid=[-3,0,3],nll=[2,0,2],cut=1,lower=-2.015625,upper=2.015625,lb=(-2.0625,-1.96875),ub=(1.96875,2.0625),left=tuple(-v for v in plateau),right=plateau)
  add('exact_sample_still_refined',grid=[-2,-1,0,1,2],nll=[4,1,0,1,4],cut=1,lower=-1.0625,upper=1.0625,lb=(-1.125,-1),ub=(1,1.125),left=(-1.5,-1.25,-1.125),right=(1.5,1.25,1.125))
  add('disconnected_samples',grid=[-3,-2,-1,0,1,2,3],nll=[0,4,1,0,1,4,0],left=(-.5,-.75,-.625),right=(.5,.75,.625))
  add('existing_gap',grid=[-2,-1,0,2],nll=[4,1,0,4],flags=[True,False,True,True],lower=None,ls='failed_refit',lb=None,left=())
  add('left_grid_limit',grid=[-.5,0,2],nll=[.25,0,4],lower=None,ls='grid_limit',lb=None,left=())
  add('both_grid_limits',grid=[-.5,0,.5],nll=[.25,0,.25],lower=None,upper=None,ls='grid_limit',us='grid_limit',lb=None,ub=None,left=(),right=())
  add('invalid_anchor',flags=[True,False,True],lower=None,upper=None,ls='invalid_profile',us='invalid_profile',lb=None,ub=None,left=(),right=(),status='invalid_anchor')
  add('initial_better_minimum',nll=[-1,0,4],lower=None,upper=None,ls='invalid_profile',us='invalid_profile',lb=None,ub=None,left=(),right=(),status='better_minimum')
  for name,kwargs in [('zero_tolerance',{'tol':0}),('negative_tolerance',{'tol':-1}),('infinite_tolerance',{'tol':math.inf}),('nan_tolerance',{'tol':math.nan}),('negative_budget',{'budget':-1}),('fractional_budget',{'budget':1.5}),('large_budget',{'budget':2147483647}),('infinite_budget',{'budget':math.inf}),('nan_budget',{'budget':math.nan}),('zero_cutoff',{'cut':0})]:add(name,error=True,**kwargs)
 for filename,header,rows in [('adaptive_profiling_cases.csv',['case','callback','grid','nll','accepted','reference_parameter','reference_nll','nll_tolerance','cutoff','parameter_tolerance','max_evaluations','expected_status'],cases),('adaptive_profiling_expected.csv',['case','field','expected'],expected)]:
  with (ROOT/filename).open('w') as f:
   w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(v) for v in r] for r in rows])
 print(f'{len(cases)} cases; {len(expected)} expected fields including callback traces')
if __name__=='__main__':main()

"""Independent Decimal profile differences, declared crossing cases and binomial profile roots."""
import csv,math
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def d(x):return D.from_float(float(x))
def enc(x):
 if isinstance(x,(list,tuple)):return '|'.join(enc(v) for v in x) if x else '~'
 if x is None:return '~'
 if isinstance(x,bool):return 'true' if x else 'false'
 if isinstance(x,D):
  if x.is_nan():return 'NaN'
  f=float(x)
  if math.isinf(f):return '-Inf' if f<0 else 'Inf'
  return repr(f) if f else '0'
 return str(x)
def write(name,header,rows):
 with (ROOT/'tests/fixtures'/name).open('w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(x) for x in r] for r in rows])
with localcontext() as ctx:
 ctx.prec=120
 cases=[];profiles=[];intervals=[]
 def add(name,x,y,flags=None,ref=0,base=0,tol=1e-8,cut=1.5,status='ok',lower=None,upper=None,ls='grid_limit',us='grid_limit',lb=None,ub=None,components=1,error=False):
  flags=[True]*len(x) if flags is None else flags;cases.append([name,x,y,flags,ref,base,tol,cut,'error' if error else status])
  if error:return
  xv=list(map(d,x));yv=list(map(d,y));b=d(base);valid=[ok and v.is_finite() for ok,v in zip(flags,yv)];delta=[max(D(0),v-b) if ok else D('Infinity') for v,ok in zip(yv,valid)]
  anchor=x.index(ref)
  if valid[anchor] and abs(yv[anchor]-b)<=d(tol):delta[anchor]=D(0)
  fields=dict(grid=xv,nll=yv,accepted=flags,valid=valid,delta_nll=delta,reference_parameter=d(ref),reference_nll=b,nll_tolerance=d(tol),status=status,usable=status=='ok',failed_points=len(x)-sum(valid),accepted_points=sum(valid))
  profiles.extend([name,k,v] for k,v in fields.items())
  if status!='ok':lower=upper=lb=ub=None;ls=us='invalid_profile';components=0
  complete=lower is not None and upper is not None
  fields=dict(cutoff=d(cut),lower=lower,upper=upper,lower_status=ls,upper_status=us,lower_bracket=lb,upper_bracket=ub,complete=complete,status=('complete' if complete else 'incomplete') if status=='ok' else status,sampled_components=components)
  intervals.extend([name,k,v] for k,v in fields.items())
 quad=[-2,-1,0,1,2];cost=[4,1,0,1,4];frac=D(7)/6
 add('quadratic',quad,cost,lower=-frac,upper=frac,ls='interpolated',us='interpolated',lb=[-2,-1],ub=[1,2])
 add('shift',quad,[94,91,90,91,94],base=90,lower=-frac,upper=frac,ls='interpolated',us='interpolated',lb=[-2,-1],ub=[1,2])
 add('negative_cost',quad,[-6,-9,-10,-9,-6],base=-10,lower=-frac,upper=frac,ls='interpolated',us='interpolated',lb=[-2,-1],ub=[1,2])
 add('exact',quad,cost,cut=1,lower=-1,upper=1,ls='grid_point',us='grid_point',lb=[-2,-1],ub=[1,2])
 add('plateau',[-3,-2,-1,0,1,2,3],[4,1,1,0,1,1,4],cut=1,lower=-2,upper=2,ls='grid_point',us='grid_point',lb=[-3,-2],ub=[2,3])
 add('left_grid_limit',[-.5,0,1,2],[.25,0,1,4],upper=frac,us='interpolated',ub=[1,2])
 add('right_grid_limit',[-2,-1,0,.5],[4,1,0,.25],lower=-frac,ls='interpolated',lb=[-2,-1])
 add('flat',quad,[0]*5)
 add('single',[0],[0])
 add('failed_left',quad,cost,[True,False,True,True,True],upper=frac,ls='failed_refit',us='interpolated',ub=[1,2])
 add('infinite_left',quad,[4,'Inf',0,1,4],upper=frac,ls='failed_refit',us='interpolated',ub=[1,2])
 add('finite_failed_outside',quad,cost,[False,True,True,True,True],upper=frac,ls='failed_refit',us='interpolated',ub=[1,2])
 add('disconnected',[-3,-2,-1,0,1,2,3],[0,4,.25,0,.25,4,0],lower=-D(4)/3,upper=D(4)/3,ls='interpolated',us='interpolated',lb=[-2,-1],ub=[1,2],components=3)
 add('internal_gap',[-3,-2,-1,0,1,2,3],[0,1,.25,0,.25,1,4],[True,False,True,True,True,True,True],upper=D(13)/6,ls='failed_refit',us='interpolated',ub=[2,3],components=2)
 add('nonmonotone',[-3,-2,-1,0,1,2,3],[4,.5,1,0,.5,1,4],lower=-D(16)/7,upper=D(13)/6,ls='interpolated',us='interpolated',lb=[-3,-2],ub=[2,3])
 add('roundoff',quad,[4,1,-5e-10,1,4],lower=-frac,upper=frac,ls='interpolated',us='interpolated',lb=[-2,-1],ub=[1,2])
 add('better_minimum',quad,[4,-.1,0,1,4],status='better_minimum')
 add('failed_anchor',quad,cost,[True,True,False,True,True],status='invalid_anchor')
 add('bad_anchor_cost',quad,[4,1,.1,1,4],status='invalid_anchor')
 add('infinite_anchor',[0],['Inf'],status='invalid_anchor')
 for name,x,y,a,ref,base,tol in [('empty',[],[],[],0,0,1e-8),('duplicate',[0,0],[0,0],[True,True],0,0,1e-8),('descending',[1,0],[1,0],[True,True],0,0,1e-8),('dimension',[0,1],[0],[True,True],0,0,1e-8),('flag_length',[0],[0],[],0,0,1e-8),('missing_reference',[1],[0],[True],0,0,1e-8),('nan_cost',[0],['NaN'],[False],0,0,1e-8),('negative_inf',[0],['-Inf'],[False],0,0,1e-8),('bad_grid',['Inf'],[0],[True],0,0,1e-8),('bad_reference',[0],[0],[True],0,'Inf',1e-8),('negative_tolerance',[0],[0],[True],0,0,-1),('overflow_difference',[0],[1e308],[True],0,-1e308,1e-8)]:add(name,x,y,a,ref,base,tol,error=True)
 write('profiling_cases.csv',['case','grid','nll','accepted','reference_parameter','reference_nll','nll_tolerance','cutoff','expected_status'],cases)
 write('profiling_profile_expected.csv',['case','field','expected'],profiles)
 write('profiling_interval_expected.csv',['case','field','expected'],intervals)
 # At fixed midpoint m the nuisance optimum is q=.02/(s1+s2), M=.2.
 # The exact profile difference is the two-bin deviance for 1000 observed ages.
 k=D(3).ln();cut=d(1.920729410347062)
 def objective(m):
  s1=1/(1+(-k*(2-m)).exp());s2=1/(1+(-k*(4-m)).exp());p=D('.1')+D('.8')*s1/(s1+s2)
  return -300*(p/D('.3')).ln()-700*((1-p)/D('.7')).ln()
 def root(lo,hi,increasing):
  for _ in range(160):
   mid=(lo+hi)/2
   if (objective(mid)>cut)==increasing:hi=mid
   else:lo=mid
  return (lo+hi)/2
 lo=root(D(2),D(3),False);hi=root(D(3),D('4.5'),True)
 grid=[d(2.4+.02*i) for i in range(71)];delta=[max(D(0),objective(x)) for x in grid]
 def linear_root(target):
  for i in range(len(grid)-1):
   if grid[i]<=target<=grid[i+1]:return grid[i]+(cut-delta[i])*(grid[i+1]-grid[i])/(delta[i+1]-delta[i])
 write('profiling_optimizer_grid.csv',['parameter','expected_delta_nll'],list(zip(grid,delta)))
 write('profiling_optimizer_expected.csv',['field','expected'],[['cutoff',cut],['lower_exact',lo],['upper_exact',hi],['lower_grid',linear_root(lo)],['upper_grid',linear_root(hi)]])
 print(len(cases),'profile cases;',len(profiles),'profile fields;',len(intervals),'interval fields; exact midpoint interval',float(lo),float(hi))

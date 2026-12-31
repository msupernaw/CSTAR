"""Independent closed-form AR sums, Gaussian densities and lognormal marginal moments."""
import csv,math
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PI=D('3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679')
def dec(x):return D.from_float(float(x))
def vec(x):return [dec(v) for v in x]
def enc(x):
 if isinstance(x,(list,tuple)):return '|'.join(enc(v) for v in x) if x else '~'
 if isinstance(x,D):
  y=float(x)
  if math.isinf(y):return '-Inf' if y<0 else 'Inf'
  if math.isnan(y):return 'NaN'
  if y==0:return '0'
  return format(x,'.35g')
 return str(x)
def token(x):
 if isinstance(x,(list,tuple)):return [token(v) for v in x]
 if isinstance(x,D):return enc(x) if not x.is_finite() else repr(float(x))
 return x
def write(name,header,rows):
 with (ROOT/'tests/fixtures'/name).open('w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(v) for v in row] for row in rows])
def power(r,k):return D(1) if k==0 else r**k
def model(values,sigma,rho,mode,initial,generated):
 x=vec(values);s,r,a=dec(sigma),dec(rho),dec(initial);n=len(x);den=1-r*r;sd0=s/den.sqrt() if mode=='stationary' else s
 mu=[D(0) if mode=='stationary' else r**(i+1)*a for i in range(n)]
 v=[s*s/den if mode=='stationary' else s*s*sum((power(r,2*j) for j in range(i+1)),D(0)) for i in range(n)]
 if generated:
  e=[(power(r,i)*sd0*x[0]+s*sum((power(r,i-j)*x[j] for j in range(1,i+1)),D(0))) if mode=='stationary' else (mu[i]+s*sum((power(r,i-j)*x[j] for j in range(i+1)),D(0))) for i in range(n)]
 else:e=x
 cm=[D(0) if mode=='stationary' else r*a]+[r*e[i-1] for i in range(1,n)];sds=[sd0]+[s]*(n-1)
 z=x if generated else [(e[i]-cm[i])/sds[i] for i in range(n)]
 return dict(sigma=s,rho=r,initialization=mode,initial=a,deviations=e,conditional_means=cm,innovation_sds=sds,marginal_means=mu,marginal_variances=v,standardized_innovations=z)
def scaled(baseline,e,mu,v,mode):
 return [D(0) if b==0 else (b.ln()+x-m-(w/2 if mode=='mean' else 0)).exp() for b,x,m,w in zip(vec(baseline),e,mu,v)]
with localcontext() as ctx:
 ctx.prec=800
 paths=[];path_expected=[];nlls=[];nll_expected=[];scales=[]
 half=(2*PI).ln()/2
 def add_nll(name,e,s,r,mode='stationary',initial=0,error=False):
  if error:value='error'
  else:
   p=model(e,s,r,mode,initial,False)
   terms=[sd.ln()+half+z*z/2 for sd,z in zip(p['innovation_sds'],p['standardized_innovations'])];value=sum(terms)
   nll_expected.extend([name,'path.'+k,v] for k,v in p.items());nll_expected.extend([[name,'nll_by_year',terms],[name,'total_nll',value]])
  nlls.append([name,token(vec(e)),token(dec(s)),token(dec(r)),mode,token(dec(initial)),value])
 def add_path(name,z,s,r=0,mode='stationary',initial=0,baseline=None,parameterization='mean'):
  baseline=[500]*len(z) if baseline is None else baseline;p=model(z,s,r,mode,initial,True)
  paths.append([name,token(vec(z)),token(dec(s)),token(dec(r)),mode,token(dec(initial)),token(vec(baseline)),parameterization,'valid'])
  path_expected.extend([name,'path.'+k,v] for k,v in p.items());path_expected.extend([[name,'baseline',vec(baseline)],[name,'parameterization',parameterization],[name,'recruitment',scaled(baseline,p['deviations'],p['marginal_means'],p['marginal_variances'],parameterization)]])
  # A separately rounded observed deviation vector tests density evaluation on native inputs.
  add_nll(name, [float(x) for x in p['deviations']],s,r,mode,initial,error=s==0)
 for r in [0,.6,-.6,.999]:
  add_path('stationary_'+str(r),[1,-.5,0,2,-1],.3,r)
  add_path('conditional_'+str(r),[1,-.5,0,2,-1],.3,r,'conditional',.7)
 add_path('median',[1,0,-1],.25,.5,parameterization='median')
 add_path('zero_sigma',[2,-1,3],0,.8)
 add_path('zero_sigma_conditional',[2,-1,3],0,-.8,'conditional',2)
 add_path('single',[1],.25,.5)
 add_path('conditional_single',[-1],.25,.5,'conditional',-2)
 add_path('zero_baselines',[1,0,-1],.25,.5,baseline=[0,500,0])
 add_path('tiny_sigma',[1,-1],1e-160,.5)
 add_path('large_sigma',[0],1e153,0,baseline=[1])
 add_path('small_baselines',[1,-1],.25,0,baseline=[1e-308,2e-308])
 invalid=[('empty',[],.3,0,'stationary',0),('negative_sigma',[1],-.1,0,'stationary',0),('rho_one',[1],.3,1,'stationary',0),('rho_minus_one',[1],.3,-1,'stationary',0),('mode',[1],.3,0,'fixed',0),('ignored_initial',[1],.3,0,'stationary',1),('sigma_inf',[1],'Inf',0,'stationary',0),('rho_nan',[1],.3,'NaN','stationary',0),('initial_nan',[1],.3,0,'conditional','NaN'),('bad_innovation',['NaN'],.3,0,'stationary',0),('variance_overflow',[0],1e155,0,'stationary',0),('conditional_variance_overflow',[0,0],1e154,.9,'conditional',0),('deviation_overflow',[1e308],1e153,0,'stationary',0)]
 for name,z,s,r,mode,initial in invalid:
  paths.append([name,z,s,r,mode,initial,[500]*len(z),'mean','error'])
  if name!='deviation_overflow':add_nll('bad_'+name,z,s,r,mode,initial,error=True)
 add_nll('extreme_density',[1e308,-1e308],1e-308,.5)
 add_nll('negative_density',[0,0],.01,0)
 add_nll('zero_sigma_error',[0],0,0,error=True)
 def scale_case(name,b,e,m,v,mode='mean',error=False):
  expected='error' if error else scaled(b,vec(e),vec(m),vec(v),mode)
  scales.append([name,token(vec(b)),token(vec(e)),token(vec(m)),token(vec(v)),mode,expected])
 scale_case('ordinary',[100,500],[.2,-.3],[0,0],[.04,.09])
 scale_case('median',[100,500],[.2,-.3],[0,0],[.04,.09],'median')
 scale_case('nonzero_mean',[100,500],[.2,-.3],[.1,-.2],[.04,.09])
 scale_case('deterministic',[1,500],[.5,-2],[.5,-2],[0,0])
 scale_case('zeros',[0,0],[1000,-1000],[0,0],[1,1])
 scale_case('rescued_product',[1e-300],[1000],[0],[0])
 scale_case('rescued_negative',[1e300],[-1000],[0],[0])
 scale_case('underflow',[1],[-1000],[0],[0])
 scale_case('variance_underflow',[1],[0],[0],[1e308])
 scale_case('cancellation',[1],[1e308],[1e308],[0])
 scale_case('negative_log_overflow',[1],[-1e308],[1e308],[0])
 scale_case('median_ignores_variance',[2],[.5],[.5],[1e308],'median')
 for name,b,e,m,v,mode in [('empty',[],[],[],[],'mean'),('mismatch',[1,2],[0],[0],[0],'mean'),('negative_baseline',[-1],[0],[0],[0],'mean'),('negative_variance',[1],[0],[0],[-1],'mean'),('bad_mode',[1],[0],[0],[0],'arithmetic'),('infinite_deviation',[0],['Inf'],[0],[0],'mean'),('nan_mean',[0],[0],['NaN'],[0],'mean'),('infinite_variance',[0],[0],[0],['Inf'],'median'),('overflow',[1],[1000],[0],[0],'mean')]:scale_case(name,b,e,m,v,mode,error=True)
 write('stochastic_recruitment_paths.csv',['case','innovations','sigma','rho','initialization','initial','baseline','parameterization','expected'],paths)
 write('stochastic_recruitment_path_expected.csv',['case','field','expected'],path_expected)
 write('stochastic_recruitment_nll.csv',['case','deviations','sigma','rho','initialization','initial','expected'],nlls)
 write('stochastic_recruitment_nll_expected.csv',['case','field','expected'],nll_expected)
 write('stochastic_recruitment_scaling.csv',['case','baseline','deviations','means','variances','parameterization','expected'],scales)
 print(len(paths),'path cases;',len(path_expected),'path fields;',len(nlls),'density cases;',len(nll_expected),'diagnostic fields;',len(scales),'scaling cases')

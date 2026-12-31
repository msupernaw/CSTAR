"""Independent Decimal matrix inversion, derivative identities and Gaussian intervals."""
import csv,math
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def d(x):return D.from_float(float(x))
def vec(x):return [d(v) for v in x]
def mat(x):return [vec(r) for r in x]
def enc(x):
 if isinstance(x,(list,tuple)):return '~' if not x else (';' if isinstance(x[0],(list,tuple)) else '|').join(enc(v) for v in x)
 if x is None:return '~'
 if isinstance(x,bool):return 'true' if x else 'false'
 if isinstance(x,D):
  if x.is_nan():return 'NaN'
  y=float(x)
  if math.isinf(y):return '-Inf' if y<0 else 'Inf'
  # Serialize rounded doubles compactly to avoid long-decimal parser underflow on some R builds.
  return repr(y) if y else '0'
 return str(x)
def write(name,header,rows):
 with (ROOT/'tests/fixtures'/name).open('w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(v) for v in r] for r in rows])
def inverse(a):
 n=len(a);x=[row[:]+[D(int(i==j)) for j in range(n)] for i,row in enumerate(a)]
 for i in range(n):
  pivot=x[i][i];x[i]=[v/pivot for v in x[i]]
  for k in range(n):
   if k!=i:
    v=x[k][i];x[k]=[y-v*z for y,z in zip(x[k],x[i])]
 return [r[n:] for r in x]
def gram(c,j):return [[sum(j[i][a]*c[a][b]*j[k][b] for a in range(len(c)) for b in range(len(c))) for k in range(len(j))] for i in range(len(j))]
with localcontext() as ctx:
 ctx.prec=800
 cases=[];expected=[];delta=[];delta_expected=[];wald=[];hess=[]
 def cov(name,a,status='ok',st=1e-8,pt=1e-12,cl=1e12,rt=1e-8):
  cases.append([name,a,st,pt,cl,rt,status])
  if status=='error':return
  expected.extend([[name,'status',status],[name,'success',status=='ok']])
  if status!='ok':
   expected.extend([name,k,None] for k in ['covariance','standard_errors','correlation']);return
  a=mat(a);n=len(a);a=[[(a[i][j]+a[j][i])/2 for j in range(n)] for i in range(n)];c=inverse(a);se=[c[i][i].sqrt() for i in range(n)];corr=[[c[i][j]/se[i]/se[j] for j in range(n)] for i in range(n)]
  expected.extend([[name,'hessian',a],[name,'covariance',c],[name,'standard_errors',se],[name,'correlation',corr]])
 cov('scalar',[[4]]);cov('coupled',[[4,1],[1,3]]);cov('three',[[4,1,.5],[1,3,.25],[.5,.25,2]])
 cov('negative_correlation',[[2,-.5],[-.5,1]])
 cov('wide_diagonal',[[1e308,0],[0,1e-308]]);cov('small',[[1e-300]]);cov('large',[[1e300]])
 cov('roundoff',[[2,1.0000000001],[1,3]])
 cov('asymmetric',[[2,.5],[1,2]],'not_symmetric');cov('negative_diagonal',[[-1]],'not_positive_definite');cov('zero_diagonal',[[0]],'not_positive_definite')
 cov('indefinite',[[1,2],[2,1]],'not_positive_definite');cov('singular',[[1,1],[1,1]],'near_singular');cov('near',[[1,1],[1,1.00000000000001]],'near_singular')
 cov('condition',[[1,.9],[.9,1]],'near_singular',cl=10);cov('inverse_overflow',[[float('5e-324')]],'unrepresentable_covariance')
 for name,a,st,pt,cl,rt in [('empty',[],1e-8,1e-12,1e12,1e-8),('nonsquare',[[1,0]],1e-8,1e-12,1e12,1e-8),('ragged',[[1,0],[1]],1e-8,1e-12,1e12,1e-8),('nan',[['NaN']],1e-8,1e-12,1e12,1e-8),('inf',[['Inf']],1e-8,1e-12,1e12,1e-8),('symtol',[[1]],-1,1e-12,1e12,1e-8),('pivtol',[[1]],1e-8,-1,1e12,1e-8),('condition_limit',[[1]],1e-8,1e-12,.5,1e-8),('residual_tol',[[1]],1e-8,1e-12,1e12,-1)]:cov(name,a,'error',st,pt,cl,rt)
 def dc(name,c,j,error=False):
  delta.append([name,c,j,'error' if error else 'valid'])
  if not error:
   c=mat(c);j=mat(j);out=gram(c,j);delta_expected.extend([[name,'covariance',out],[name,'standard_errors',[out[i][i].sqrt() for i in range(len(j))]],[name,'jacobian',j]])
 dc('identity',[[2,.5],[.5,1]],[[1,0],[0,1]])
 dc('scales',[[2,.5],[.5,1]],[[2,0],[0,3]])
 dc('derived',[[2,.5],[.5,1]],[[1,2],[0,0],[-1,1]])
 dc('scalar',[[.25]],[[2],[0],[-3]])
 dc('zero',[[2,.5],[.5,1]],[[0,0]])
 for name,c,j in [('singular',[[1,1],[1,1]],[[1,0]]),('negative',[[-1]],[[1]]),('asymmetric',[[2,1],[0,2]],[[1,0]]),('dimension',[[1]],[[1,0]]),('empty',[[1]],[]),('nonfinite',[[1]],[['Inf']]),('overflow',[[1e308]],[[2]])]:dc(name,c,j,True)
 for name,x,se,z,error in [('default',[1,-2],[.5,1],1.959963984540054,False),('explicit',[0,2],[1,0],2,False),('tiny',[1e-308],[1e-309],1.96,False),('empty',[],[],1.96,True),('mismatch',[1],[1,2],1.96,True),('negative',[1],[-1],1.96,True),('zero_critical',[1],[1],0,True),('nonfinite',[1],['Inf'],1.96,True),('overflow',[1e308],[1e308],1.96,True)]:
  if error:lo=hi='error'
  else:
   xv=vec(x);sv=vec(se);zd=d(z);lo=[v-zd*s for v,s in zip(xv,sv)];hi=[v+zd*s for v,s in zip(xv,sv)]
  wald.append([name,x,se,z,lo,hi])
 for name,kind,x,status,raw,center in [('quadratic','quadratic',[2,-1],'valid',[[4,1],[1,3]],[7,-1]),('zero','zero',[1,2],'valid',[[0,0],[0,0]],[0,0]),('nonsymmetric','nonsymmetric',[1,2],'asymmetric',[[1,2],[3,1]],[5,5]),('cubic','cubic',[2,-1],'valid',[[12,0],[0,-6]],[12,3]),('empty','quadratic',[],'error',[],[]),('dimension','wrong',[1,2],'error',[],[]),('nonfinite','nonfinite',[1],'error',[],[]),('step_zero','zero',[1],'error',[],[]),('step_tiny','zero',[1],'error',[],[])]:
  step=0 if name=='step_zero' else 1e-320 if name=='step_tiny' else 1e-5
  hess.append([name,kind,x,step,status,raw,center])
 write('uncertainty_covariance.csv',['case','hessian','symmetry_tolerance','pivot_tolerance','condition_limit','residual_tolerance','expected_status'],cases)
 write('uncertainty_covariance_expected.csv',['case','field','expected'],expected)
 write('uncertainty_delta.csv',['case','covariance','jacobian','expected'],delta)
 write('uncertainty_delta_expected.csv',['case','field','expected'],delta_expected)
 write('uncertainty_wald.csv',['case','estimates','standard_errors','critical_value','expected_lower','expected_upper'],wald)
 write('uncertainty_hessian.csv',['case','function_name','parameters','relative_step','expected','raw_hessian','gradient'],hess)
 # Exact observed information at the noiseless benchmark optimum: residual terms vanish.
 q=D('.02');m=D(3);mort=D('.2');k=D(3).ln();s=[D('.25'),D('.75')];ds=[-k*v*(1-v) for v in s];chain=D('1.25');dp=D('.8')*(ds[0]-s[0]*sum(ds))*chain
 h=[[D(0)]*3 for _ in range(3)]
 for i in range(5):
  t=D(i)/4;pred=q*100*(-mort*t).exp();g=[pred,pred*sum(ds)*chain,-mort*t*pred]
  for a in range(3):
   for b in range(3):h[a][b]+=g[a]*g[b]/D('.01')
  h[1][1]+=200*dp*dp/D('.21')
 c=inverse(h);j=[[q,0,0],[0,chain,0],[0,0,mort]];physical=gram(c,j)
 write('uncertainty_optimizer_expected.csv',['field','expected'],[['hessian',h],['covariance',c],['standard_errors',[c[i][i].sqrt() for i in range(3)]],['physical_covariance',physical],['physical_standard_errors',[physical[i][i].sqrt() for i in range(3)]]])
 print(len(cases),'curvature cases;',len(delta),'delta cases;',len(wald),'Wald cases;',len(hess),'Hessian cases')

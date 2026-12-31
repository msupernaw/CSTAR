"""Independent Decimal diagnostic arithmetic and polynomial finite-difference references."""
import csv,math
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def dec(x):return D.from_float(float(x))
def enc(x):
 if isinstance(x,(list,tuple)):return '|'.join(enc(v) for v in x) if x else '~'
 if isinstance(x,bool):return 'true' if x else 'false'
 if x is None:return '~'
 if isinstance(x,D):
  if x.is_nan():return 'NaN'
  y=float(x)
  if math.isinf(y):return '-Inf' if y<0 else 'Inf'
  if y==0:return '0'
  return format(x,'.35g')
 return str(x)
def write(file,header,rows):
 with (ROOT/'tests/fixtures'/file).open('w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows([[enc(x) for x in r] for r in rows])
with localcontext() as ctx:
 ctx.prec=800
 gradients=[];gradient_expected=[];bounds=[];bound_expected=[];fds=[];fit=[];fit_expected=[]
 def gc(name,a,n,atol=1e-5,rtol=1e-4,error=False):
  gradients.append([name,a,n,atol,rtol,'error' if error else 'valid'])
  if error:return
  a=list(map(dec,a));n=list(map(dec,n));atol=dec(atol);rtol=dec(rtol)
  errors=[abs(x-y) for x,y in zip(a,n)];t=[atol+rtol*max(abs(x),abs(y)) for x,y in zip(a,n)]
  scaled=[e/v if v>0 else (D(0) if e==0 else D('Infinity')) for e,v in zip(errors,t)]
  fields=dict(analytic=a,numerical=n,absolute_errors=errors,tolerances=t,scaled_errors=scaled,absolute_tolerance=atol,relative_tolerance=rtol,passed=all(e<=v for e,v in zip(errors,t)))
  gradient_expected.extend([name,k,v] for k,v in fields.items())
 gc('exact',[1,-2,0],[1,-2,0]);gc('pass',[1,-2],[1.00001,-2.00002]);gc('fail',[1,-2],[1.1,-2]);gc('absolute_only',[0],[1e-6],1e-5,0);gc('relative_only_zero',[0],[0],0,1e-4);gc('overflow_difference',[1e308],[-1e308]);gc('tiny',[1e-300],[2e-300],1e-310,0)
 for name,a,n,atol,rtol in [('empty',[],[],1e-5,1e-4),('length',[1],[1,2],1e-5,1e-4),('nan',['NaN'],[0],1e-5,1e-4),('inf',[0],['Inf'],1e-5,1e-4),('negative',[0],[0],-1,0),('zero_tolerances',[0],[0],0,0),('relative_one',[0],[0],0,1),('tolerance_overflow',[1e308],[1e308],1e308,.9)]:gc(name,a,n,atol,rtol,True)
 def bd(name,x,l,u,t=1e-6,error=False):
  bounds.append([name,x,l,u,t,'error' if error else 'valid'])
  if error:return
  x=list(map(dec,x));l=list(map(dec,l));u=list(map(dec,u));t=dec(t)
  dl=[a-b for a,b in zip(x,l)];du=[b-a for a,b in zip(x,u)]
  nl=[b.is_finite() and d<=t*max(D(1),abs(a),abs(b)) for a,b,d in zip(x,l,dl)]
  nu=[b.is_finite() and d<=t*max(D(1),abs(a),abs(b)) for a,b,d in zip(x,u,du)]
  fields=dict(parameters=x,lower=l,upper=u,lower_distances=dl,upper_distances=du,near_lower=nl,near_upper=nu,fixed=[a==b for a,b in zip(l,u)],tolerance=t,any_near_boundary=any(nl+nu))
  bound_expected.extend([name,k,v] for k,v in fields.items())
 bd('interior',[.02,3,.2],[0,.5,0],['Inf',5.5,'Inf']);bd('endpoints',[0,1],[0,0],[1,1]);bd('near',[1e-7,.9999999],[0,0],[1,1]);bd('unbounded',[0,-2],['-Inf','-Inf'],['Inf','Inf'],0);bd('fixed',[2],[2],[2]);bd('wide',[1e308],[-1e308],[1.5e308]);bd('one_side',[-2],['-Inf'],[0]);bd('tiny',[1e-308],[0],[1e-307],0)
 for name,x,l,u,t in [('empty',[],[],[],1e-6),('dimension',[0],[0,0],[1],1e-6),('outside',[2],[0],[1],1e-6),('reversed',[0],[1],[-1],1e-6),('wrong_infinity',[0],['Inf'],['Inf'],1e-6),('nan',[0],['NaN'],[1],1e-6),('bad_x',['Inf'],[0],['Inf'],1e-6),('negative_tolerance',[0],[0],[1],-1),('large_tolerance',[0],[0],[1],1)]:bd(name,x,l,u,t,True)
 def fd(name,kind,x,step=1e-5,error=False):
  if error:fds.append([name,kind,x,step,'error','~','~','~']);return
  xf=list(map(float,x));h=[float(step)*max(1,abs(a)) for a in xf];hf=[dec((a+b)-a) for a,b in zip(xf,h)];hb=[dec(a-(a-b)) for a,b in zip(xf,h)];a=list(map(dec,x))
  if kind=='quadratic':value=sum((i+1)*(v-1)**2 for i,v in enumerate(a));g=[2*(i+1)*(v-1) for i,v in enumerate(a)]
  elif kind=='coupled':value=(a[0]+2*a[1])**2+3*a[0];g=[2*(a[0]+2*a[1])+3,4*(a[0]+2*a[1])]
  elif kind=='cubic':value=sum(v**3 for v in a);g=[3*v*v+f*b for v,f,b in zip(a,hf,hb)]
  else:value=sum((i+1)*v for i,v in enumerate(a));g=[D(i+1) for i in range(len(a))]
  fds.append([name,kind,x,step,value,g,hf,hb])
 fd('quadratic','quadratic',[2,-1,.25]);fd('minimum','quadratic',[1,1]);fd('coupled','coupled',[2,-1]);fd('cubic','cubic',[-2,.25]);fd('linear','linear',[0,2,-3])
 for name,kind,x,step in [('empty','linear',[],1e-5),('nan','linear',['NaN'],1e-5),('step_zero','linear',[1],0),('step_large','linear',[1],.5),('unrepresentable','linear',[1],1e-320),('nonfinite_callback','infinite',[0],1e-5),('step_overflow','linear',[float.fromhex('0x1.fffffffffffffp+1023')],.1)]:fd(name,kind,x,step,True)
 def fr(name,g,reported=2,status='converged',iterations=10,evaluations=20,gtol=1e-5,otol=1e-8,terms=None,error=False):
  terms=[-1,3] if terms is None else terms
  fit.append([name,g,reported,status,iterations,evaluations,gtol,otol,terms,'error' if error else 'valid'])
  if error:return
  total=sum(map(dec,terms));available=g is not None;norm=max(abs(dec(v)) for v in g) if available else None
  consistent=total.is_finite() and dec(reported).is_finite() and abs(total-dec(reported))<=dec(otol)*max(D(1),abs(total),abs(dec(reported)))
  small=available and norm<=dec(gtol);passed=consistent and small
  fields=dict(gradient=g,gradient_inf_norm=norm,reported_objective=dec(reported),backend_status=status,iterations=iterations,evaluations=evaluations,gradient_tolerance=dec(gtol),objective_tolerance=dec(otol),objective_consistent=consistent,gradient_available=available,gradient_small=small,diagnostics_passed=passed,converged=status=='converged' and passed,objective_total=total)
  fit_expected.extend([name,k,v] for k,v in fields.items())
 fr('success',[0,0]);fr('small_gradient',[1e-6,-2e-6]);fr('large_gradient',[.1,0]);fr('missing_gradient',None);fr('failure',[0,0],status='failed');fr('iterations',[.1,0],status='iteration_limit');fr('evaluations',[0,0],status='evaluation_limit');fr('unknown',[0,0],status='unknown',iterations=-1,evaluations=-1);fr('inconsistent',[0,0],reported=2.1);fr('infinite_cost',None,reported='Inf',terms=['Inf',3]);fr('zero_tolerance',[0,0],gtol=0,otol=0)
 for name,g,reported,status,it,ev,gt,ot in [('bad_gradient',[0],2,'converged',1,1,1e-5,1e-8),('nan_gradient',['NaN',0],2,'failed',1,1,1e-5,1e-8),('bad_status',[0,0],2,'success',1,1,1e-5,1e-8),('negative_count',[0,0],2,'converged',-2,1,1e-5,1e-8),('fractional_count',[0,0],2,'converged',1,1.5,1e-5,1e-8),('bad_report',[0,0],'NaN','failed',1,1,1e-5,1e-8),('bad_gtol',[0,0],2,'converged',1,1,-1,1e-8),('bad_otol',[0,0],2,'converged',1,1,1e-5,1)]:fr(name,g,reported,status,it,ev,gt,ot,error=True)
 write('fit_gradient_checks.csv',['case','analytic','numerical','absolute_tolerance','relative_tolerance','expected'],gradients)
 write('fit_gradient_expected.csv',['case','field','expected'],gradient_expected)
 write('fit_bounds.csv',['case','parameters','lower','upper','tolerance','expected'],bounds)
 write('fit_bounds_expected.csv',['case','field','expected'],bound_expected)
 write('fit_finite_differences.csv',['case','function_name','parameters','relative_step','expected_objective','expected_gradient','forward_steps','backward_steps'],fds)
 write('fit_reports.csv',['case','gradient','reported_objective','backend_status','iterations','evaluations','gradient_tolerance','objective_tolerance','contributions','expected'],fit)
 write('fit_reports_expected.csv',['case','field','expected'],fit_expected)
 write('optimizer_recovery.csv',['survey','time','observed_index','sd','count_1','count_2'],[[i+1,D(i)/4,D('.02')*100*(-D('.2')*D(i)/4).exp(),D('.1'),60,140] for i in range(5)])
 write('optimizer_starts.csv',['start','catchability','midpoint','mortality'],[[1,.01,2,.1],[2,.04,4,.4],[3,.015,3.5,.3]])
 print(len(gradients),'gradient cases;',len(bounds),'bound cases;',len(fds),'finite differences;',len(fit),'fit reports')

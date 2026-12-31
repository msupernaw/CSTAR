"""Optional SciPy adapter. See examples/optimizers/README.md."""
import csv
import math
from pathlib import Path
import cstar as cs
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[2]
LOWER=[-7,-3,-4];UPPER=[-1,3,0]


def verify_box_optimum():
    objective=lambda x:(x[0]+1)**2+(x[1]-3)**2+4
    gradient=lambda x:[2*(x[0]+1),2*(x[1]-3)]
    fit=minimize(objective,[1.,0.],jac=gradient,method='L-BFGS-B',bounds=[(0,2),(-2,1)])
    assert fit.success
    point=list(fit.x)+[2.];g=gradient(fit.x)+[-4.]
    diagnostic=cs.box_gradient_diagnostics(point,g,[0,-2,2],[2,1,2],1e-5)
    assert diagnostic['stationary'] and diagnostic['gradient_inf_norm']==4 and diagnostic['kkt_inf_norm']==0
    assert all(abs(a-b)<1e-10 for a,b in zip(point,[0,1,2]))
    print('box-constrained optimum:',point,'raw gradient norm',diagnostic['gradient_inf_norm'],'KKT residual',diagnostic['kkt_inf_norm'])


class Model:
    def __init__(self):
        with (ROOT/'tests/fixtures/optimizer_recovery.csv').open() as f:self.data=list(csv.DictReader(f))
    def physical(self,u):return [cs.positive_transform(u[0]),cs.bounded_transform(u[1],.5,5.5),cs.positive_transform(u[2])]
    def objective(self,u):
        q,m,mort=self.physical(u);s=[cs.selectivity_logistic(a,m,math.log(3)) for a in (2,4)];names=[];terms=[]
        for i,r in enumerate(self.data):
            survey=cs.survey_index([100,100],[mort,mort],s,[1,1],float(r['time']),q)
            p=cs.observed_age_composition(survey['vulnerable_numbers_at_age'],[[.9,.1],[.1,.9]])
            names.extend([f'index_{i+1}',f'ages_{i+1}'])
            terms.extend([cs.normal_nll(float(r['observed_index']),survey['expected_index'],float(r['sd'])),cs.multinomial_nll([float(r['count_1']),float(r['count_2'])],p)])
        return cs.assemble_objective(names,terms)
    def gradient(self,u):
        q,m,mort=self.physical(u);k=math.log(3);s=[cs.selectivity_logistic(a,m,k) for a in (2,4)]
        ds=[-k*v*(1-v) for v in s];total=sum(s);dt=sum(ds);chain=(m-.5)*(5.5-m)/5
        p=.1+.8*s[0]/total;dp=.8*(ds[0]*total-s[0]*dt)/total**2*chain;g=[0.,0.,0.]
        for r in self.data:
            t=float(r['time']);pred=q*100*math.exp(-mort*t)*total;factor=(pred-float(r['observed_index']))/float(r['sd'])**2
            g[0]+=factor*pred;g[1]+=factor*pred*dt/total*chain+(-float(r['count_1'])/p+float(r['count_2'])/(1-p))*dp;g[2]+=factor*(-mort*t*pred)
        return g


def uncertainty_summary(model,report):
    point=report['optimizer_parameters']
    numerical=cs.finite_difference_hessian(model.gradient,point)
    assert numerical['symmetry_passed']
    curvature=cs.covariance_from_hessian(numerical['raw_hessian'])
    assert curvature['success'],curvature['status']
    q,m,mort=report['parameters']
    jacobian=[[q,0,0],[0,(m-.5)*(5.5-m)/5,0],[0,0,mort]]
    physical=cs.delta_method_covariance(curvature['covariance'],jacobian)
    intervals=cs.wald_intervals(point,curvature['standard_errors'])
    lower=model.physical(intervals['lower']);upper=model.physical(intervals['upper'])
    assert all(l<v<h for l,v,h in zip(lower,report['parameters'],upper))
    def flat(values):return [x for row in values for x in row] if values and isinstance(values[0],list) else values
    with (ROOT/'tests/fixtures/uncertainty_optimizer_expected.csv').open() as stream:references=list(csv.DictReader(stream))
    values={'hessian':numerical['hessian'],'covariance':curvature['covariance'],'standard_errors':curvature['standard_errors'],
            'physical_covariance':physical['covariance'],'physical_standard_errors':physical['standard_errors']}
    for row in references:
        expected=[float(x) for x in row['expected'].replace(';','|').split('|')]
        assert all(abs(a-b)<=1e-7+1e-4*abs(b) for a,b in zip(flat(values[row['field']]),expected)),row['field']
    print('physical SE',physical['standard_errors'],'transformed 95% intervals',list(zip(lower,upper)))
    return dict(curvature=curvature,physical=physical,working_intervals=intervals,lower=lower,upper=upper)


def profile_summary(model,reference):
    with (ROOT/'tests/fixtures/profiling_optimizer_grid.csv').open() as stream:nominal=list(csv.DictReader(stream))
    with (ROOT/'tests/fixtures/profiling_optimizer_expected.csv').open() as stream:expected={r['field']:float(r['expected']) for r in csv.DictReader(stream)}
    ref=reference['parameters'][1];grid=sorted(set([float(r['parameter']) for r in nominal]+[ref]))
    def refit(value,maxiter=500):
        fixed=cs.inverse_bounded_transform(value,.5,5.5)
        def embed(free):return [free[0],fixed,free[1]]
        def nuisance_gradient(free):
            g=model.gradient(embed(free));return [g[0],g[2]]
        result=minimize(lambda v:model.objective(embed(v))['total'],[reference['optimizer_parameters'][0],reference['optimizer_parameters'][2]],jac=nuisance_gradient,
                        method='L-BFGS-B',bounds=[(LOWER[0],UPPER[0]),(LOWER[2],UPPER[2])],options={'gtol':1e-8,'ftol':1e-14,'maxiter':maxiter,'maxls':50})
        full=embed(result.x);physical=model.physical(full)
        assert abs(physical[1]-value)<1e-12
        return cs.make_fit_result(['catchability','mortality'],[physical[0],physical[2]],list(result.x),model.objective(full),float(result.fun),nuisance_gradient(result.x),
                                  'SciPy/L-BFGS-B (nuisance)',backend_status(result),str(result.message),int(result.nit),int(result.nfev),1e-4)
    costs=[];accepted=[];reports=[]
    for value in grid:
        if value==ref:costs.append(reference['objective']['total']);accepted.append(reference['converged']);reports.append(None)
        else:
            report=refit(value);costs.append(report['objective']['total']);accepted.append(report['converged']);reports.append(report)
    profile=cs.likelihood_profile(grid,costs,accepted,ref,reference['objective']['total'],1e-7)
    assert profile['usable'],[(x,r['backend_status'],r['gradient_inf_norm']) for x,r in zip(grid,reports) if r is not None and not r['converged']]
    interval=cs.profile_likelihood_interval(profile,expected['cutoff']);assert interval['complete'] and interval['sampled_components']==1
    assert abs(interval['lower']-expected['lower_grid'])<1e-5 and abs(interval['upper']-expected['upper_grid'])<1e-5
    assert abs(interval['lower']-expected['lower_exact'])<5e-4 and abs(interval['upper']-expected['upper_exact'])<5e-4
    for row in nominal:
        i=grid.index(float(row['parameter']))
        if profile['valid'][i]:assert abs(profile['delta_nll'][i]-float(row['expected_delta_nll']))<1e-5
    adaptive_reports=[]
    def qualified_refit(value):
        report=refit(value);adaptive_reports.append((value,report))
        return dict(nll=report['objective']['total'],accepted=report['converged'])
    refined=cs.refine_profile_interval(profile,qualified_refit,expected['cutoff'],1e-6,100)
    assert refined['complete'],refined
    assert refined['evaluations']==len(adaptive_reports)<=100
    for side in ('lower','upper'):
        assert abs(refined[side]-expected[side+'_exact'])<1e-6
        a,b=refined[side+'_bracket'];assert b-a<=1e-6
    print('refined midpoint interval',refined['lower'],refined['upper'],'new nuisance refits',refined['evaluations'])
    # A genuinely limited nuisance refit inside the confidence region must block the lower endpoint.
    gap=min(range(len(grid)),key=lambda i:abs(grid[i]-2.9));limited=refit(grid[gap],maxiter=0);assert not limited['converged']
    incomplete_cost=costs[:];incomplete_flags=accepted[:];incomplete_cost[gap]=limited['objective']['total'];incomplete_flags[gap]=limited['converged']
    blocked=cs.profile_likelihood_interval(cs.likelihood_profile(grid,incomplete_cost,incomplete_flags,ref,reference['objective']['total'],1e-7),expected['cutoff'])
    assert not blocked['complete'] and blocked['lower'] is None and blocked['lower_status']=='failed_refit'
    print('midpoint profile interval',interval['lower'],interval['upper'],'exact',expected['lower_exact'],expected['upper_exact'],'rejected points',profile['failed_points'],'failed-refit check',blocked['lower_status'])
    return dict(profile=profile,interval=interval,nuisance_reports=reports,blocked=blocked,refined=refined,adaptive_reports=adaptive_reports)


def backend_status(result):
    if result.success:return 'converged'
    if result.status==1:
        text=str(result.message).upper()
        if 'ITERATION' in text:return 'iteration_limit'
        if 'EVALUATION' in text:return 'evaluation_limit'
        return 'unknown'
    return 'failed'


def run():
    model=Model();reports=[]
    with (ROOT/'tests/fixtures/optimizer_starts.csv').open() as f:starts=list(csv.DictReader(f))
    for row in starts:
        start=[cs.inverse_positive_transform(float(row['catchability'])),cs.inverse_bounded_transform(float(row['midpoint']),.5,5.5),cs.inverse_positive_transform(float(row['mortality']))]
        assert cs.check_gradient(model.gradient(start),cs.finite_difference_gradient(lambda x:model.objective(x)['total'],start)['gradient'])['passed']
        result=minimize(lambda u:model.objective(u)['total'],start,jac=model.gradient,method='L-BFGS-B',bounds=list(zip(LOWER,UPPER)),options={'gtol':1e-8,'ftol':1e-14,'maxiter':500,'maxls':50})
        status=backend_status(result)
        report=cs.make_fit_result(['catchability','midpoint','mortality'],model.physical(result.x),list(result.x),model.objective(result.x),float(result.fun),model.gradient(result.x),'SciPy/L-BFGS-B',status,str(result.message),int(result.nit),int(result.nfev),1e-4)
        assert report['converged'],report
        assert all(abs(a-b)<tol for a,b,tol in zip(report['parameters'],[.02,3,.2],[1e-6,1e-4,1e-4]))
        assert cs.check_gradient(model.gradient(result.x),cs.finite_difference_gradient(lambda x:model.objective(x)['total'],list(result.x))['gradient'])['passed']
        bounds=cs.parameter_bound_diagnostics(report['parameters'],[0,.5,0],[math.inf,5.5,math.inf]);assert not bounds['any_near_boundary']
        uncertainty_summary(model,report)
        reports.append(report)
        print('start',row['start'],report['parameters'],'objective',report['objective']['total'],'gradient',report['gradient_inf_norm'],'converged',report['converged'])
    profile_summary(model,min(reports,key=lambda r:r['objective']['total']))
    start=[math.log(.01),cs.inverse_bounded_transform(2,.5,5.5),math.log(.1)]
    limited=minimize(lambda u:model.objective(u)['total'],start,jac=model.gradient,method='L-BFGS-B',bounds=list(zip(LOWER,UPPER)),options={'maxiter':0})
    status=backend_status(limited)
    failed=cs.make_fit_result(['catchability','midpoint','mortality'],model.physical(limited.x),list(limited.x),model.objective(limited.x),float(limited.fun),model.gradient(limited.x),'SciPy/L-BFGS-B',status,str(limited.message),int(limited.nit),int(limited.nfev),1e-4)
    assert not failed['converged'] and failed['backend_status']!='converged'
    assert max(r['objective']['total'] for r in reports)-min(r['objective']['total'] for r in reports)<1e-7
    print('limited run:',failed['backend_status'],'converged',failed['converged'])
    print('objective breakdown:',reports[0]['objective'])
    return reports


if __name__=='__main__':
    verify_box_optimum()
    run()

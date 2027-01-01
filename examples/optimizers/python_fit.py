"""Optional SciPy adapter. See examples/optimizers/README.md."""
import csv
import math
from pathlib import Path
import cstar as cs
def minimize(*args,**kwargs):
    from scipy.optimize import minimize as scipy_minimize
    return scipy_minimize(*args,**kwargs)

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
    def __init__(self,data=None):
        if data is None:
            with (ROOT/'tests/fixtures/optimizer_recovery.csv').open() as f:data=list(csv.DictReader(f))
        self.data=[dict(row) for row in data]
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


def bootstrap_datasets(model,parameters):
    q,m,mort=parameters;s=[cs.selectivity_logistic(a,m,math.log(3)) for a in (2,4)]
    p=.1+.8*s[0]/sum(s);datasets={}
    with (ROOT/'tests/fixtures/optimizer_bootstrap_data.csv').open() as stream:draws=list(csv.DictReader(stream))
    for row in draws:
        index=int(row['survey'])-1;design=model.data[index];n=int(float(design['count_1'])+float(design['count_2']));u=float(row['composition_uniform'])
        assert n==int(row['sample_size']) and float(design['time'])==float(row['time']) and float(design['sd'])==float(row['sd']) and 0<u<1
        mass=(1-p)**n;cdf=mass;k=0
        while u>cdf and k<n:k+=1;mass*=(n-k+1)/k*p/(1-p);cdf+=mass
        survey=cs.survey_index([100,100],[mort,mort],s,[1,1],float(design['time']),q)
        observed=survey['expected_index']+float(design['sd'])*float(row['normal_z'])
        assert abs(observed-float(row['expected_index']))<1e-6 and k==int(row['count_1']) and n-k==int(row['count_2'])
        datum=dict(design,observed_index=observed,count_1=k,count_2=n-k)
        datasets.setdefault(int(row['replicate']),[]).append(datum)
    return {key:Model(data) for key,data in datasets.items()}


def bootstrap_refit(model,start,maxiter=500):
    result=minimize(lambda u:model.objective(u)['total'],list(start),jac=model.gradient,method='L-BFGS-B',bounds=list(zip(LOWER,UPPER)),
                    options={'gtol':1e-6,'ftol':1e-14,'maxiter':maxiter,'maxls':50})
    report=cs.make_fit_result(['catchability','midpoint','mortality'],model.physical(result.x),list(result.x),model.objective(result.x),float(result.fun),model.gradient(result.x),
                              'SciPy/L-BFGS-B (bootstrap)',backend_status(result),str(result.message),int(result.nit),int(result.nfev),1e-4)
    box=cs.box_gradient_diagnostics(report['optimizer_parameters'],report['gradient'],LOWER,UPPER,1e-4)
    accepted=report['backend_status']=='converged' and report['objective_consistent'] and box['stationary']
    return dict(report=report,box=box,accepted=accepted)


def bootstrap_summary(model,reference):
    assert reference['converged']
    with (ROOT/'tests/fixtures/optimizer_bootstrap_settings.csv').open() as stream:settings=next(csv.DictReader(stream))
    with (ROOT/'tests/fixtures/optimizer_bootstrap_fit_expected.csv').open() as stream:oracle={int(r['replicate']):r for r in csv.DictReader(stream)}
    with (ROOT/'tests/fixtures/optimizer_bootstrap_summary_expected.csv').open() as stream:full_summary=list(csv.DictReader(stream))
    tolerances=[2e-7,2e-5,2e-5];names=['catchability','midpoint','mortality'];datasets=bootstrap_datasets(model,reference['parameters']);reports=[]
    assert len(datasets)==int(settings['replicates'])==199
    for index,data in sorted(datasets.items()):
        if index in (1,100,199) or int(oracle[index]['mortality_at_lower_bound']):
            assert cs.check_gradient(data.gradient(reference['optimizer_parameters']),cs.finite_difference_gradient(lambda u:data.objective(u)['total'],reference['optimizer_parameters'])['gradient'])['passed']
        fitted=bootstrap_refit(data,reference['optimizer_parameters']);reports.append(fitted)
        if fitted['accepted']:
            expected=[float(oracle[index][name]) for name in names];point=fitted['report']['parameters']
            assert all(abs(a-b)<=t for a,b,t in zip(point,expected,tolerances)),index
            u=[cs.inverse_positive_transform(expected[0]),cs.inverse_bounded_transform(expected[1],.5,5.5),cs.inverse_positive_transform(expected[2])]
            oracle_cost=data.objective(u)['total']
            assert abs(oracle_cost-float(oracle[index]['objective']))<1e-5 and abs(fitted['report']['objective']['total']-oracle_cost)<1e-6,index
        else:print('rejected bootstrap',index,fitted['report']['backend_status'],fitted['report']['message'],'KKT',fitted['box']['kkt_inf_norm'])
    flags=[r['accepted'] for r in reports];assert sum(flags)>=2
    summaries={}
    for j,name in enumerate(names):
        raw=[r['report']['parameters'][j] for r in reports];expected=[float(oracle[i][name]) for i in sorted(datasets)]
        for method in ('percentile','basic'):
            answer=cs.bootstrap_interval(reference['parameters'][j],raw,flags,float(settings['confidence']),method)
            conditional=cs.bootstrap_interval(reference['parameters'][j],expected,flags,float(settings['confidence']),method)
            for field in ('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper'):assert abs(answer[field]-conditional[field])<2*tolerances[j],(name,method,field)
            if all(flags):
                row=next(r for r in full_summary if int(r['parameter'])==j+1 and int(r['method'])==(method=='basic'))
                for field in ('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper'):assert abs(answer[field]-float(row[field]))<2*tolerances[j]
            summaries[name,method]=answer
            print('bootstrap',name,method,'interval',answer['lower'],answer['upper'],'bias',answer['bias'],'SE',answer['standard_error'],'bias MC SE',answer['bias_mc_standard_error'],'successful',answer['successful'],'failed',answer['failed'])
    limited=bootstrap_refit(datasets[1],reference['optimizer_parameters'],0);assert not limited['accepted'] and limited['report']['backend_status']!='converged'
    for j,name in enumerate(names):
        augmented=cs.bootstrap_interval(reference['parameters'][j],[r['report']['parameters'][j] for r in reports]+[limited['report']['parameters'][j]],flags+[False])
        assert augmented['failed']==199-sum(flags)+1 and augmented['successful']==sum(flags)
        assert augmented['lower']==summaries[name,'percentile']['lower'] and augmented['upper']==summaries[name,'percentile']['upper']
    stress_data=Model([dict(row,observed_index=2.) for row in model.data]);stress=bootstrap_refit(stress_data,reference['optimizer_parameters'])
    with (ROOT/'tests/fixtures/optimizer_bootstrap_bound_expected.csv').open() as stream:stress_expected=next(csv.DictReader(stream))
    assert stress['accepted'] and stress['box']['active_lower'][2] and not stress['report']['gradient_small']
    assert all(abs(a-float(stress_expected[name]))<tol for a,name,tol in zip(stress['report']['parameters'],names,tolerances))
    assert abs(stress['report']['objective']['total']-float(stress_expected['objective']))<1e-6
    path=ROOT/'build/examples/bootstrap-python.csv';path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['kind','replicate','accepted','backend_status','message','objective_consistent','gradient_inf_norm','kkt_inf_norm','active_bounds','catchability','midpoint','mortality','objective','iterations','evaluations','log_catchability','midpoint_coordinate','log_mortality','objective_components','raw_gradient_converged','gradient_log_catchability','gradient_midpoint_coordinate','gradient_log_mortality','reported_objective','optimizer'])
        source=dict(report=reference,box=cs.box_gradient_diagnostics(reference['optimizer_parameters'],reference['gradient'],LOWER,UPPER,1e-4),accepted=True)
        for kind,index,value in [('reference',0,source)]+[('bootstrap',i,r) for i,r in enumerate(reports,1)]+[('limited_replay',1,limited),('boundary_stress',0,stress)]:
            r=value['report'];b=value['box'];components='|'.join(f'{n}={v!r}' for n,v in zip(r['objective']['names'],r['objective']['weighted_contributions']))
            writer.writerow([kind,index,value['accepted'],r['backend_status'],r['message'],r['objective_consistent'],r['gradient_inf_norm'],b['kkt_inf_norm'],any(b['active_lower']) or any(b['active_upper']),*r['parameters'],r['objective']['total'],r['iterations'],r['evaluations'],*r['optimizer_parameters'],components,r['converged'],*r['gradient'],r['reported_objective'],r['optimizer']])
    print('bootstrap accepted',sum(flags),'of',len(flags),'limited replay',limited['report']['backend_status'],'reports',path)
    return dict(reports=reports,summaries=summaries,limited=limited,stress=stress,report_path=path)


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
    reference=min(reports,key=lambda r:r['objective']['total'])
    profile_summary(model,reference)
    bootstrap_summary(model,reference)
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

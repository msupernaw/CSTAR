import math
import unittest
import cstar as cs
import test_observations as obs


def fn(kind):
    if kind=='quadratic':return lambda x:sum((i+1)*(v-1)**2 for i,v in enumerate(x))
    if kind=='coupled':return lambda x:(x[0]+2*x[1])**2+3*x[0]
    if kind=='cubic':return lambda x:sum(v**3 for v in x)
    if kind=='infinite':return lambda x:math.inf
    return lambda x:sum((i+1)*v for i,v in enumerate(x))


class FitDiagnosticsTests(unittest.TestCase):
    close=obs.ObservationTests.close
    def check(self,a,text):
        if text=='~':self.assertIsNone(a)
        elif all(x in ('true','false') for x in text.split('|')):
            e=[x=='true' for x in text.split('|')];self.assertEqual(a if isinstance(a,list) else [a],e)
        else:self.close(a,obs.vec(text))

    def test_references(self):
        for file,expected,call in [('fit_gradient_checks.csv','fit_gradient_expected.csv',lambda r:cs.check_gradient(obs.vec(r['analytic']),obs.vec(r['numerical']),float(r['absolute_tolerance']),float(r['relative_tolerance']))),
                                   ('fit_bounds.csv','fit_bounds_expected.csv',lambda r:cs.parameter_bound_diagnostics(obs.vec(r['parameters']),obs.vec(r['lower']),obs.vec(r['upper']),float(r['tolerance'])))]:
            values={}
            for r in obs.rows(file):
                with self.subTest(case=r['case']):
                    if r['expected']=='error':
                        with self.assertRaises(ValueError):call(r)
                    else:values[r['case']]=call(r)
            for r in obs.rows(expected):
                with self.subTest(case=r['case'],field=r['field']):self.check(values[r['case']][r['field']],r['expected'])
        for r in obs.rows('fit_finite_differences.csv'):
            with self.subTest(case=r['case']):
                args=[fn(r['function_name']),obs.vec(r['parameters']),float(r['relative_step'])]
                if r['expected_objective']=='error':
                    with self.assertRaises(ValueError):cs.finite_difference_gradient(*args)
                else:
                    v=cs.finite_difference_gradient(*args);self.close(v['objective'],float(r['expected_objective']))
                    self.close(v['gradient'],obs.vec(r['expected_gradient']),1e-7)
                    self.close(v['forward_steps'],obs.vec(r['forward_steps']),1e-15);self.close(v['backward_steps'],obs.vec(r['backward_steps']),1e-15)
                    self.assertEqual(v['evaluations'],2*len(args[1])+1)

    def test_fit_reports(self):
        values={}
        for r in obs.rows('fit_reports.csv'):
            objective=cs.assemble_objective(['survey','ages'],obs.vec(r['contributions']))
            args=[['q','midpoint'],[.02,3],[-3.9,0],objective,float(r['reported_objective']),None if r['gradient']=='~' else obs.vec(r['gradient']),
                  'test/backend',r['backend_status'],'backend detail',float(r['iterations']),float(r['evaluations']),float(r['gradient_tolerance']),float(r['objective_tolerance'])]
            with self.subTest(case=r['case']):
                if r['expected']=='error':
                    with self.assertRaises(ValueError):cs.make_fit_result(*args)
                else:
                    v=cs.make_fit_result(*args);self.assertEqual(v['parameter_names'],args[0]);self.close(v['parameters'],args[1]);self.close(v['optimizer_parameters'],args[2]);self.assertEqual(v['optimizer'],'test/backend');self.assertEqual(v['message'],'backend detail')
                    v['objective_total']=v['objective']['total'];values[r['case']]=v
        for r in obs.rows('fit_reports_expected.csv'):
            with self.subTest(case=r['case'],field=r['field']):
                if r['field']=='backend_status':self.assertEqual(values[r['case']][r['field']],r['expected'])
                else:self.check(values[r['case']][r['field']],r['expected'])

    def test_contracts(self):
        x=[2,1];calls=[]
        def objective(point):
            calls.append(point[:]);v=sum(y*y for y in point);point[0]=999;return v
        result=cs.finite_difference_gradient(objective,x)
        self.close(result['gradient'],[4,2],1e-7);self.assertEqual(len(calls),5);self.assertEqual(x,[2,1])
        def broken(point):raise RuntimeError('callback failure')
        with self.assertRaises(RuntimeError):cs.finite_difference_gradient(broken,[1])
        with self.assertRaises(ValueError):cs.finite_difference_gradient(1,[1])
        names=['q','m'];p=[.02,3];u=[-3.9,0];g=[0,0];obj=cs.assemble_objective(['data'],[2]);obj['total']=999
        v=cs.make_fit_result(names,p,u,obj,2,g,'backend','converged','ok',-1,10)
        self.assertTrue(v['converged']);self.assertEqual(v['objective']['total'],2);self.assertEqual(obj['total'],999)
        v['parameters'][0]=999;v['gradient'][0]=999;v['parameter_names'][0]='changed'
        self.assertEqual(p,[.02,3]);self.assertEqual(g,[0,0]);self.assertEqual(names,['q','m'])
        for bad in (True,[],1j,'1',None):
            with self.assertRaises(ValueError):cs.finite_difference_gradient(fn('linear'),[bad])
            with self.assertRaises(ValueError):cs.check_gradient([bad],[0])
            with self.assertRaises(ValueError):cs.parameter_bound_diagnostics([0],[bad],[1])

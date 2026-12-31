import math
import unittest
import cstar as cs
import test_observations as obs


def matrix(text):return [] if text in ('~','') else [obs.vec(x) for x in text.split(';')]
def flat(x):return [v for row in x for v in row] if isinstance(x,list) and x and isinstance(x[0],list) else x

def gradient(kind):
    if kind=='quadratic':return lambda x:[4*x[0]+x[1],x[0]+3*x[1]]
    if kind=='nonsymmetric':return lambda x:[x[0]+2*x[1],3*x[0]+x[1]]
    if kind=='cubic':return lambda x:[3*v*v for v in x]
    if kind=='wrong':return lambda x:[0]
    if kind=='nonfinite':return lambda x:[math.inf]*len(x)
    return lambda x:[0]*len(x)


class UncertaintyTests(unittest.TestCase):
    close=obs.ObservationTests.close
    def check(self,a,text):
        if text=='~':self.assertIsNone(a)
        elif text in ('true','false'):self.assertEqual(a,text=='true')
        else:self.close(flat(a),obs.vec(text.replace(';','|')),1e-323)

    def test_covariance(self):
        values={}
        for r in obs.rows('uncertainty_covariance.csv'):
            args=[matrix(r['hessian'])]+[float(r[k]) for k in ('symmetry_tolerance','pivot_tolerance','condition_limit','residual_tolerance')]
            with self.subTest(case=r['case']):
                if r['expected_status']=='error':
                    with self.assertRaises(ValueError):cs.covariance_from_hessian(*args)
                else:
                    v=cs.covariance_from_hessian(*args);self.assertEqual(v['status'],r['expected_status']);values[r['case']]=v
                    if v['success']:
                        self.assertLessEqual(v['inverse_residual'],v['residual_tolerance']);self.assertLessEqual(v['scaled_condition'],v['condition_limit']);self.assertGreater(v['minimum_scaled_pivot'],v['pivot_tolerance'])
        for r in obs.rows('uncertainty_covariance_expected.csv'):
            with self.subTest(case=r['case'],field=r['field']):
                if r['field']=='status':self.assertEqual(values[r['case']][r['field']],r['expected'])
                else:self.check(values[r['case']][r['field']],r['expected'])

    def test_delta(self):
        values={}
        for r in obs.rows('uncertainty_delta.csv'):
            with self.subTest(case=r['case']):
                if r['expected']=='error':
                    with self.assertRaises(ValueError):cs.delta_method_covariance(matrix(r['covariance']),matrix(r['jacobian']))
                else:values[r['case']]=cs.delta_method_covariance(matrix(r['covariance']),matrix(r['jacobian']))
        for r in obs.rows('uncertainty_delta_expected.csv'):
            with self.subTest(case=r['case'],field=r['field']):self.check(values[r['case']][r['field']],r['expected'])

    def test_wald_and_hessian(self):
        for r in obs.rows('uncertainty_wald.csv'):
            args=[obs.vec(r['estimates']),obs.vec(r['standard_errors']),float(r['critical_value'])]
            if r['expected_lower']=='error':
                with self.assertRaises(ValueError):cs.wald_intervals(*args)
            else:
                v=cs.wald_intervals(*args);self.check(v['lower'],r['expected_lower']);self.check(v['upper'],r['expected_upper'])
        for r in obs.rows('uncertainty_hessian.csv'):
            args=[gradient(r['function_name']),obs.vec(r['parameters']),float(r['relative_step'])]
            with self.subTest(case=r['case']):
                if r['expected']=='error':
                    with self.assertRaises(ValueError):cs.finite_difference_hessian(*args)
                else:
                    v=cs.finite_difference_hessian(*args);self.close(flat(v['raw_hessian']),flat(matrix(r['raw_hessian'])),1e-7);self.close(v['gradient'],obs.vec(r['gradient']))
                    self.assertEqual(v['symmetry_passed'],r['expected']=='valid');self.assertEqual(v['evaluations'],2*len(args[1])+1)
                    if not v['symmetry_passed']:self.assertEqual(cs.covariance_from_hessian(v['raw_hessian'])['status'],'not_symmetric')

    def test_properties_and_domains(self):
        h=[[4,1],[1,3]];r=cs.covariance_from_hessian(h);c=r['covariance']
        for i in range(2):
            for j in range(2):self.close(sum(h[i][k]*c[k][j] for k in range(2)),int(i==j))
        for scale in [.01,100]:
            scaled=cs.covariance_from_hessian([[scale*x for x in row] for row in h]);self.close(flat(scaled['covariance']),[x/scale for x in flat(c)])
        self.close(flat(cs.delta_method_covariance(c,[[1,0],[0,1]])['covariance']),flat(c))
        if r['inverse_residual']>0:self.assertEqual(cs.covariance_from_hessian(h,residual_tolerance=r['inverse_residual']/2)['status'],'inaccurate_inverse')
        p=[2,-1];calls=[]
        def g(x):
            calls.append(x[:]);v=[4*x[0]+x[1],x[0]+3*x[1]];x[0]=999;return v
        v=cs.finite_difference_hessian(g,p);self.assertEqual(len(calls),5);self.assertEqual(p,[2,-1]);v['hessian'][0][0]=999;self.assertNotEqual(v['raw_hessian'][0][0],999)
        r['covariance'][0][0]=999;self.assertEqual(h,[[4,1],[1,3]])
        def broken(x):raise RuntimeError('callback')
        with self.assertRaises(RuntimeError):cs.finite_difference_hessian(broken,[1])
        for bad in (True,1j,'1',None):
            with self.assertRaises(ValueError):cs.covariance_from_hessian([[bad]])
            with self.assertRaises(ValueError):cs.finite_difference_hessian(gradient('zero'),[bad])
            with self.assertRaises(ValueError):cs.wald_intervals([0],[bad])

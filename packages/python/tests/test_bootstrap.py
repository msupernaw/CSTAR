import math
import unittest
import cstar as cs
import test_observations as obs

class BootstrapTests(unittest.TestCase):
    def close(self,a,b):
        a=a if isinstance(a,list) else [a];b=b if isinstance(b,list) else [b];self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):
            if math.isnan(y):self.assertTrue(math.isnan(x))
            else:self.assertLessEqual(abs(x-y),1e-14 if y==0 else 1e-11*abs(y))
    def test_references(self):
        results={}
        for r in obs.rows('bootstrap_cases.csv'):
            flags=[] if r['accepted']=='~' else [s=='true' for s in r['accepted'].split('|')]
            args=(float(r['estimate']),obs.vec(r['replicate_estimates']),flags,float(r['confidence']),r['method'])
            with self.subTest(case=r['case']):
                if r['expected_status']=='error':
                    with self.assertRaises(ValueError):cs.bootstrap_interval(*args)
                else:
                    result=cs.bootstrap_interval(*args);results[r['case']]=result;self.assertEqual(result['status'],r['expected_status'])
        for r in obs.rows('bootstrap_expected.csv'):
            with self.subTest(case=r['case'],field=r['field']):
                value=results[r['case']][r['field']];text=r['expected']
                if text=='~':self.assertTrue(value is None or value==[])
                elif r['field'] in ('method','status'):self.assertEqual(value,text)
                elif all(s in ('true','false') for s in text.split('|')):self.assertEqual(value if isinstance(value,list) else [value],[s=='true' for s in text.split('|')])
                else:self.close(value,obs.vec(text))
    def test_properties_and_types(self):
        values=[0,1,2,4,9];flags=[True]*5;point=3
        for method in ('percentile','basic'):
            a=cs.bootstrap_interval(point,values,flags,.95,method)
            b=cs.bootstrap_interval(point,values[::-1],flags,.95,method)
            for field in ('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper'):self.close(a[field],b[field])
            shifted=cs.bootstrap_interval(point+7,[v+7 for v in values],flags,.95,method)
            self.close(shifted['lower'],a['lower']+7);self.close(shifted['upper'],a['upper']+7);self.close(shifted['bias'],a['bias']);self.close(shifted['standard_error'],a['standard_error'])
            reflected=cs.bootstrap_interval(-2*point,[-2*v for v in values],flags,.95,method)
            self.close(reflected['lower'],-2*a['upper']);self.close(reflected['upper'],-2*a['lower']);self.close(reflected['bias'],-2*a['bias']);self.close(reflected['standard_error'],2*a['standard_error'])
            a['replicate_estimates'][0]=999;a['successful_estimates'][0]=999;a['accepted'][0]=False
            self.assertEqual(values,[0,1,2,4,9]);self.assertEqual(flags,[True]*5)
        for bad in (True,None,'1',math.inf):
            with self.assertRaises(ValueError):cs.bootstrap_interval(bad,[0,1],[True,True])
        for vals,flags in [([True,1],[True,True]),([0,1],[1,True]),([0,1],[None,True])]:
            with self.assertRaises(ValueError):cs.bootstrap_interval(0,vals,flags)
        with self.assertRaises(ValueError):cs.bootstrap_interval(0,[0,1],[True,True],True)

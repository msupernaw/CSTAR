import math
import unittest
import cstar as cs
import test_observations as obs


def flags(text):return [] if text=='~' else [v=='true' for v in text.split('|')]


class ProfilingTests(unittest.TestCase):
    close=obs.ObservationTests.close
    def check(self,value,text):
        if text=='~':self.assertIsNone(value)
        elif all(v in ('true','false') for v in text.split('|')):self.assertEqual(value if isinstance(value,list) else [value],flags(text))
        else:self.close(value,obs.vec(text))

    def test_references(self):
        profiles={};intervals={}
        for r in obs.rows('profiling_cases.csv'):
            args=[obs.vec(r['grid']),obs.vec(r['nll']),flags(r['accepted']),float(r['reference_parameter']),float(r['reference_nll']),float(r['nll_tolerance'])]
            with self.subTest(case=r['case']):
                if r['expected_status']=='error':
                    with self.assertRaises(ValueError):cs.likelihood_profile(*args)
                else:
                    p=cs.likelihood_profile(*args);profiles[r['case']]=p;self.assertEqual(p['status'],r['expected_status'])
                    intervals[r['case']]=cs.profile_likelihood_interval(p,float(r['cutoff']))
                    self.assertEqual(intervals[r['case']]['profile'],p)
        for file,values in [('profiling_profile_expected.csv',profiles),('profiling_interval_expected.csv',intervals)]:
            for r in obs.rows(file):
                with self.subTest(case=r['case'],field=r['field']):
                    value=values[r['case']][r['field']]
                    if r['field'] in ('status','lower_status','upper_status'):self.assertEqual(value,r['expected'])
                    else:self.check(value,r['expected'])

    def test_nuisance_and_contracts(self):
        grid=[-1,0,.5,1,1.5,2,3];cost=[]
        for x in grid:
            eta=2-(x-1)/3
            nll=7+(4*(x-1)**2+2*(x-1)*(eta-2)+3*(eta-2)**2)/2
            cost.append(nll)
            self.assertLessEqual(nll,7+2*(x-1)**2+1e-12)
            self.close((x-1)+3*(eta-2),0)
        accepted=[True]*len(grid);p=cs.likelihood_profile(grid,cost,accepted,1,7)
        interval=cs.profile_likelihood_interval(p,11/24);self.close(interval['lower'],.5);self.close(interval['upper'],1.5)
        shifted=cs.profile_likelihood_interval(cs.likelihood_profile(grid,[v+1000 for v in cost],accepted,1,1007),11/24)
        self.close(shifted['lower'],interval['lower']);self.close(shifted['upper'],interval['upper'])
        p['delta_nll']=[999]*len(grid);p['status']='fake';self.close(cs.profile_likelihood_interval(p,11/24)['lower'],.5)
        interval['profile']['grid'][0]=-999;self.assertEqual(grid[0],-1);self.assertEqual(p['grid'][0],-1)
        for cutoff in (0,-1,math.inf,math.nan):
            with self.assertRaises(ValueError):cs.profile_likelihood_interval(p,cutoff)
        for bad in (1,None,'true'):
            with self.assertRaises(ValueError):cs.likelihood_profile([0],[0],[bad],0,0)
        with self.assertRaises(ValueError):cs.profile_likelihood_interval({})

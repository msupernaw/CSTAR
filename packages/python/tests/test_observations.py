import csv
import math
from pathlib import Path
import unittest
import cstar as cs

ROOT=Path(__file__).resolve().parents[3]
def vec(text):return [] if text in ('','~') else [float(x) for x in text.split('|')]
def rows(name):
    with (ROOT/'tests/fixtures'/name).open() as stream:return list(csv.DictReader(stream))


class ObservationTests(unittest.TestCase):
    def close(self,actual,expected,atol=1e-10):
        a=actual if isinstance(actual,list) else [actual];e=expected if isinstance(expected,list) else [expected]
        self.assertEqual(len(a),len(e))
        for x,y in zip(a,e):
            self.assertFalse(math.isnan(x))
            if math.isinf(y):self.assertEqual(x,y)
            else:
                self.assertTrue(math.isfinite(x));self.assertLessEqual(abs(x-y),atol+1e-12*abs(y))

    def test_scalar_fixtures(self):
        for row in rows('observations_scalar.csv'):
            args=[float(row[k]) for k in ('observed','expected','spread')]
            if row['parameterization']!='~':args.append(row['parameterization'])
            with self.subTest(row=row):
                if row['expected_value']=='error':
                    with self.assertRaises(ValueError):getattr(cs,row['routine'])(*args)
                else:self.close(getattr(cs,row['routine'])(*args),float(row['expected_value']))

    def test_survey_and_composition_fixtures(self):
        results={}
        for row in rows('survey_cases.csv'):
            n,z,s,w=(vec(row[k]) for k in ('numbers','total','selectivity','weights'))
            value=cs.survey_index(n,z,s,w,float(row['survey_time']),float(row['catchability']),row['index_type']);results[row['case']]=value
            self.assertEqual(len(value['index_at_age']),len(n));self.assertEqual(n,vec(row['numbers']))
            self.close(sum(value['index_at_age']),value['expected_index'],1e-323)
        for row in rows('survey_expected.csv'):
            with self.subTest(row=row):
                if row['field']=='index_type':self.assertEqual(results[row['case']][row['field']],row['expected'])
                else:self.close(results[row['case']][row['field']],vec(row['expected']),1e-323)
        for row in rows('age_composition_cases.csv'):
            if row['expected']=='error':
                with self.assertRaises(ValueError):cs.age_composition(vec(row['values']))
            else:self.close(cs.age_composition(vec(row['values'])),vec(row['expected']),1e-323)

    def test_multinomial_fixtures(self):
        results={}
        for row in rows('multinomial_cases.csv'):
            counts,p=vec(row['counts']),vec(row['probabilities'])
            with self.subTest(case=row['case']):
                if row['expected_nll']=='error':
                    with self.assertRaises(ValueError):cs.multinomial_nll(counts,p)
                else:
                    expected=float(row['expected_nll'])
                    self.close(cs.multinomial_nll(counts,p),expected,1e-323 if 0<expected<1e-100 else 1e-10)
                if row['diagnostics']=='yes':results[row['case']]=cs.multinomial_residuals(counts,p)
                else:
                    if row['diagnostics']=='error' or sum(counts)==0:
                        with self.assertRaises(ValueError):cs.multinomial_residuals(counts,p)
        for row in rows('multinomial_expected.csv'):
            with self.subTest(case=row['case'],field=row['field']):self.close(results[row['case']][row['field']],vec(row['expected']))

    def test_likelihood_identities(self):
        half=0.5*math.log(2*math.pi)
        self.close(cs.normal_nll(0,0,1),half)
        self.assertLess(cs.normal_nll(0,0,.01),0)
        for x,pred,sd in ((1,2,.5),(10,10,.2),(3,4,1)):
            self.close(cs.lognormal_nll(x,pred,sd),cs.lognormal_nll(x,pred*math.exp(-sd*sd/2),sd,'median'))
            self.close(cs.lognormal_residual(pred,pred,sd),sd/2)
            self.close(cs.lognormal_residual(pred,pred,sd,'median'),0)
            self.close(cs.normal_nll(10*x,10*pred,10*sd),cs.normal_nll(x,pred,sd)+math.log(10))
            self.close(cs.lognormal_nll(10*x,10*pred,sd),cs.lognormal_nll(x,pred,sd)+math.log(10))
        counts=[2,3,5];p=[.2,.3,.5]
        self.close(cs.multinomial_nll(counts,p),cs.multinomial_nll(counts[::-1],p[::-1]))
        self.close(cs.age_composition([1,2,3]),cs.age_composition([100,200,300]))
        n,z,s,w=[100,50],[.2,.4],[.5,1],[1,2]
        first=cs.survey_index(n,z,s,w,.5,.2,'biomass');second=cs.survey_index(n,z,s,w,.5,.4,'biomass')
        self.close(second['expected_index'],2*first['expected_index'])
        self.close(cs.survey_index(n,z,s,w,0)['numbers_at_survey'],n)
        self.assertEqual(cs.survey_index(n,z,s,w,.5,0)['expected_index'],0)
        self.assertEqual(n,[100,50]);self.assertEqual(s,[.5,1])

    def test_invalid_inputs(self):
        invalid=[lambda:cs.survey_index([],[],[],[],0),lambda:cs.survey_index([1],[0,0],[1],[1],0),
                 lambda:cs.survey_index([1],[0],[-1],[1],0),lambda:cs.survey_index([1],[0],[1],[-1],0),
                 lambda:cs.survey_index([1],[0],[1],[1],1.1),lambda:cs.survey_index([1],[0],[1],[1],0,-1),
                 lambda:cs.survey_index([1],[0],[1],[1],0,1,'weight'),
                 lambda:cs.survey_index([1e308],[0],[1e308],[1],0,0),
                 lambda:cs.multinomial_residuals([0,0],[.5,.5])]
        for fn in invalid:
            with self.assertRaises(ValueError):fn()
        for bad in (True,[],1j,'1',None):
            with self.assertRaises(ValueError):cs.normal_nll(bad,0,1)
            with self.assertRaises(ValueError):cs.multinomial_nll([bad],[1])

    def test_shared_simulated_observations(self):
        with (ROOT/'examples/data/observation_draws.csv').open() as stream:draws=list(csv.DictReader(stream))
        prediction=25;sdlog=.2
        for row in draws:
            z=float(row['lognormal_z']);observed=prediction*math.exp(-sdlog*sdlog/2+sdlog*z)
            self.close(cs.lognormal_residual(observed,prediction,sdlog),z)
            uniforms=vec(row['uniforms']);counts=[sum(u<.25 for u in uniforms),sum(u>=.25 for u in uniforms)]
            self.assertEqual(sum(counts),200)
            self.assertTrue(math.isfinite(cs.multinomial_nll(counts,[.25,.75])))

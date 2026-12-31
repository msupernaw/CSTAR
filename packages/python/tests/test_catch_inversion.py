import csv
import math
from pathlib import Path
import unittest
import cstar as cs

FIXTURES=Path(__file__).resolve().parents[3]/'tests/fixtures'
def vec(text): return [] if text in ('','~') else [float(x) for x in text.split('|')]
def mat(text): return [] if text in ('','~') else [vec(row) for row in text.split(';')]
def flat(x): return [v for row in x for v in flat(row)] if isinstance(x,list) else [x]
def rows(name):
    with (FIXTURES/name).open() as stream: return list(csv.DictReader(stream))


class CatchInversionTests(unittest.TestCase):
    def close(self,actual,expected,atol=1e-323):
        actual,expected=flat(actual),flat(expected)
        self.assertEqual(len(actual),len(expected))
        for a,e in zip(actual,expected):
            self.assertTrue(math.isfinite(a) and a >= 0)
            self.assertLessEqual(abs(a-e),atol+1e-12*abs(e))

    def test_forward_references(self):
        results={}
        for row in rows('catch_forward_cases.csv'):
            n,m,s,shares,w=vec(row['numbers']),vec(row['natural']),mat(row['selectivity']),vec(row['shares']),vec(row['weights'])
            value=cs.catch_at_fishing_level(n,m,s,shares,w,float(row['fishing_level']),float(row['dt']))
            results[row['case']]=value
            for field in ('fishing_mortality','catch_numbers','catch_biomass'):
                self.assertEqual(len(value[field]),len(shares))
                self.assertTrue(all(len(v)==len(n) for v in value[field]))
            for a in range(len(n)):
                self.close(value['survivors'][a]+value['natural_deaths'][a]+sum(v[a] for v in value['catch_numbers']),n[a],1e-12)
            self.close(sum(value['fleet_catch_numbers']),value['total_catch_numbers'],1e-12)
            self.close(sum(value['fleet_catch_biomass']),value['total_catch_biomass'],1e-12)
            self.assertEqual(n,vec(row['numbers']));self.assertEqual(s,mat(row['selectivity']))
        for row in rows('catch_forward_expected.csv'):
            with self.subTest(case=row['case'],field=row['field']): self.close(results[row['case']][row['field']],mat(row['expected']))

    def test_curve_references(self):
        results={}
        for row in rows('catch_curve_cases.csv'):
            n,m,s,shares,w=vec(row['numbers']),vec(row['natural']),mat(row['selectivity']),vec(row['shares']),vec(row['weights'])
            levels,dt=vec(row['levels']),float(row['dt'])
            value=cs.catch_curve(n,m,s,shares,w,levels,dt);results[row['case']]=value
            self.assertEqual(value['fishing_levels'],levels)
            self.assertEqual(len(value['fleet_catch_numbers']),len(levels))
            for i,f in enumerate(levels):
                forward=cs.catch_at_fishing_level(n,m,s,shares,w,f,dt)
                self.close(value['total_catch_numbers'][i],forward['total_catch_numbers'])
                self.close(value['total_catch_biomass'][i],forward['total_catch_biomass'])
                self.assertEqual(len(value['fleet_catch_numbers'][i]),len(shares))
            ordered=sorted(zip(levels,value['total_catch_numbers']))
            self.assertEqual([x[1] for x in ordered],sorted(x[1] for x in ordered))
        for row in rows('catch_curve_expected.csv'):
            with self.subTest(case=row['case'],field=row['field']): self.close(results[row['case']][row['field']],mat(row['expected']))

    def test_solver_references(self):
        for row in rows('catch_targets.csv'):
            n,m,s,shares,w=vec(row['numbers']),vec(row['natural']),mat(row['selectivity']),vec(row['shares']),vec(row['weights'])
            target,lo,hi,dt=float(row['target']),float(row['lower']),float(row['upper']),float(row['dt'])
            atol,rtol,ftol=float(row['catch_tolerance']),float(row['relative_tolerance']),float(row['fishing_tolerance'])
            value=cs.solve_catch_target(n,m,s,shares,w,target,row['catch_type'],lo,hi,dt,atol,rtol,ftol,int(row['max_iterations']))
            with self.subTest(case=row['case']):
                self.assertEqual(value['status'],row['status']);self.assertEqual(value['converged'],row['status']=='converged')
                self.assertLessEqual(abs(value['fishing_level']-float(row['expected_fishing'])),2e-8)
                self.close(value['achieved_catch'],float(row['expected_catch']),2e-7)
                self.assertEqual(value['residual'],value['achieved_catch']-target)
                self.assertEqual(value['residual_tolerance'],atol+rtol*target)
                self.assertEqual(value['evaluations'],2+value['iterations'])
                self.assertTrue(lo <= value['lower'] <= value['fishing_level'] <= value['upper'] <= hi)
                self.assertLessEqual(value['catch_lower'],value['catch_upper']+1e-10)
                if int(row['expected_iterations'])>=0: self.assertEqual(value['iterations'],int(row['expected_iterations']))
                if value['converged']: self.assertLessEqual(abs(value['residual']),value['residual_tolerance'])
                rates=cs.fishing_mortality_at_age([value['fishing_level']*share for share in shares],s)
                independent=0.0
                for a in range(len(n)):
                    z=cs.total_mortality(m[a],[f[a] for f in rates])
                    for f in rates:
                        independent+=(cs.baranov_catch_numbers(n[a],f[a],z,dt) if row['catch_type']=='numbers'
                                      else cs.baranov_catch_biomass(n[a],w[a],f[a],z,dt))
                self.close(value['achieved_catch'],independent,1e-10)

    def test_roundtrips_and_annual_consistency(self):
        n,m,s,shares,w=[100,50],[.2,.3],[[.2,1],[1,.5]],[.7,.3],[1,3]
        for f in (0,.01,.1,.7,2):
            forward=cs.catch_at_fishing_level(n,m,s,shares,w,f)
            for metric,field in (('numbers','total_catch_numbers'),('biomass','total_catch_biomass')):
                solved=cs.solve_catch_target(n,m,s,shares,w,forward[field],metric,0,3)
                self.assertTrue(solved['converged'])
                self.assertLessEqual(abs(solved['fishing_level']-f),2e-8)
            annual=cs.annual_population_step(n,m,forward['fishing_mortality'],w,[0,1],0)
            self.close(forward['total_catch_biomass'],annual['total_catch_biomass'])
            half_rates=cs.catch_at_fishing_level(n,[x/2 for x in m],s,shares,w,f/2,2)
            self.close(forward['total_catch_numbers'],half_rates['total_catch_numbers'])
        result=cs.catch_at_fishing_level(n,m,s,shares,w,.5)
        result['numbers_at_start'][0]=999;result['fishing_mortality'][0][0]=999
        self.assertEqual(n,[100,50]);self.assertEqual(s,[[.2,1],[1,.5]])

    def test_invalid_inputs(self):
        base=([100],[.2],[[1]],[1],[2],50)
        invalid=[lambda: cs.catch_at_fishing_level([],[],[],[],[],0),
                 lambda: cs.catch_at_fishing_level([1],[0,0],[[1]],[1],[1],0),
                 lambda: cs.catch_at_fishing_level([1],[0],[[1,2]],[1],[1],0),
                 lambda: cs.catch_at_fishing_level([1],[0],[[-1]],[1],[1],0),
                 lambda: cs.catch_at_fishing_level([1],[0],[[1]],[.5],[1],0),
                 lambda: cs.catch_at_fishing_level([1],[0],[[1]],[-1],[1],0),
                 lambda: cs.catch_at_fishing_level([1],[0],[[1]],[1],[-1],0),
                 lambda: cs.catch_at_fishing_level([1],[0],[[1]],[1],[1],-1),
                 lambda: cs.catch_at_fishing_level([1],[0],[[1]],[1],[1],0,-1),
                 lambda: cs.catch_at_fishing_level([0],[1e308],[[1e308]],[1],[1],1e308),
                 lambda: cs.catch_at_fishing_level([1e308],[0],[[1]],[1],[1e308],1),
                 lambda: cs.catch_curve([1],[0],[[1]],[1],[1],[]),
                 lambda: cs.catch_curve([1],[0],[[1]],[1],[1],[math.nan])]
        for changes in ({'target':-1},{'target':math.nan},{'catch_type':'weight'},{'catch_type':1},
                        {'fishing_upper':0},{'fishing_lower':-1},{'dt':-1},{'catch_tolerance':-1},
                        {'relative_tolerance':1},{'catch_tolerance':0,'relative_tolerance':0},
                        {'fishing_tolerance':0},{'max_iterations':0},{'max_iterations':1.5},{'max_iterations':True},
                        {'target':1e308,'catch_tolerance':1e308,'relative_tolerance':.9}):
            args=list(base);kwargs=dict(changes)
            if 'target' in kwargs: args[-1]=kwargs.pop('target')
            invalid.append(lambda args=args,kwargs=kwargs: cs.solve_catch_target(*args,**kwargs))
        for fn in invalid:
            with self.assertRaises(ValueError): fn()
        for value in (True,[],1j,'1',10**1000):
            with self.assertRaises(ValueError): cs.catch_at_fishing_level([value],[0],[[1]],[1],[1],0)

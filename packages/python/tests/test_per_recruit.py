import csv
import math
from pathlib import Path
import unittest
import cstar as cs

FIXTURES=Path(__file__).resolve().parents[3]/'tests/fixtures'
def vec(text): return [] if text in ('','~') else [float(x) for x in text.split('|')]
def mat(text): return [] if text in ('','~') else [vec(row) for row in text.split(';')]
def flat(value): return [x for row in value for x in flat(row)] if isinstance(value,list) else [value]
def rows(name):
    with (FIXTURES/name).open() as stream: return list(csv.DictReader(stream))


class PerRecruitTests(unittest.TestCase):
    def close(self,actual,expected,atol=1e-323,rtol=1e-12):
        actual,expected=flat(actual),flat(expected)
        self.assertEqual(len(actual),len(expected))
        for a,e in zip(actual,expected):
            self.assertTrue(math.isfinite(a) and a >= 0)
            self.assertLessEqual(abs(a-e),atol+rtol*abs(e))

    def test_equilibrium_and_summaries(self):
        for row in rows('per_recruit_equilibrium.csv'):
            args=vec(row['total']),row['plus_group']=='1'
            if row['expected']=='error':
                with self.assertRaises(ValueError): cs.equilibrium_numbers_per_recruit(*args)
            else: self.close(cs.equilibrium_numbers_per_recruit(*args),vec(row['expected']))
        results={}
        for row in rows('per_recruit_cases.csv'):
            m,f,w,matr=vec(row['natural']),mat(row['fishing']),vec(row['weights']),vec(row['maturity'])
            plus=row['plus_group']=='1'
            result=cs.per_recruit(m,f,w,matr,float(row['spawn_time']),float(row['female_fraction']),plus)
            results[row['case']]=result
            self.assertEqual(len(result['numbers_per_recruit']),len(m))
            for field in ('catch_numbers_per_recruit','yield_per_recruit'):
                self.assertEqual(len(result[field]),len(f))
                self.assertTrue(all(len(v)==len(m) for v in result[field]))
            self.close(cs.advance_numbers_at_age(result['numbers_per_recruit'],result['total_mortality'],1,plus),result['numbers_per_recruit'],1e-12)
            self.close(sum(result['natural_deaths_per_recruit'])+result['total_catch_numbers_per_recruit']+result['terminal_outflow_per_recruit'],1,1e-12)
        for row in rows('per_recruit_expected.csv'):
            with self.subTest(case=row['case'],field=row['field']): self.close(results[row['case']][row['field']],mat(row['expected']))

    def test_curves_and_targets(self):
        curves={}
        for row in rows('spr_curve_cases.csv'):
            m,s,shares,w,matr=vec(row['natural']),mat(row['selectivity']),vec(row['shares']),vec(row['weights']),vec(row['maturity'])
            levels,t,ff,plus=vec(row['levels']),float(row['spawn_time']),float(row['female_fraction']),row['plus_group']=='1'
            result=cs.spr_curve(m,s,shares,levels,w,matr,t,ff,plus);curves[row['case']]=result
            self.assertEqual(result['fishing_levels'],levels)
            self.assertEqual(len(result['fleet_yield_per_recruit']),len(levels))
            self.assertTrue(all(len(v)==len(shares) for v in result['fleet_yield_per_recruit']))
            for i,level in enumerate(levels):
                f=cs.fishing_mortality_at_age([level*share for share in shares],s)
                self.close(result['spr'][i],cs.spawning_potential_ratio(m,f,w,matr,t,ff,plus))
                self.close(sum(result['fleet_yield_per_recruit'][i]),result['total_yield_per_recruit'][i],1e-12)
        for row in rows('spr_curve_expected.csv'):
            with self.subTest(case=row['case'],field=row['field']): self.close(curves[row['case']][row['field']],mat(row['expected']))
        for row in rows('spr_targets.csv'):
            result=cs.solve_spr_target(vec(row['natural']),mat(row['selectivity']),vec(row['shares']),vec(row['weights']),vec(row['maturity']),
                 float(row['target']),float(row['lower']),float(row['upper']),float(row['spawn_time']),float(row['female_fraction']),
                 row['plus_group']=='1',float(row['spr_tolerance']),float(row['fishing_tolerance']),int(row['max_iterations']))
            with self.subTest(case=row['case']):
                self.assertEqual(result['status'],row['status'])
                self.assertEqual(result['converged'],row['status']=='converged')
                self.assertLessEqual(abs(result['fishing_level']-float(row['expected_fishing'])),2e-8)
                self.close(result['spr'],float(row['expected_spr']),2e-10)
                self.assertEqual(result['residual'],result['spr']-result['target'])
                self.assertEqual(result['evaluations'],2+result['iterations'])
                self.assertTrue(result['lower'] <= result['fishing_level'] <= result['upper'])
                self.assertGreaterEqual(result['spr_lower']+1e-12,result['spr_upper'])
                if int(row['expected_iterations'])>=0: self.assertEqual(result['iterations'],int(row['expected_iterations']))
                if result['converged']: self.assertLessEqual(abs(result['residual']),float(row['spr_tolerance']))

    def test_stationary_projection_and_scaling(self):
        m=[.2]*3;f=[[.1,.2,.3],[.05,.1,.15]];w=[1,2,4];matr=[0,.5,1]
        value=cs.per_recruit(m,f,w,matr,.25,.5)
        projected=cs.project_population([0]*3,m,f,w,matr,[1]*300,.25,.5)
        self.close(projected['numbers'][-1],value['numbers_per_recruit'],1e-10)
        self.close(projected['years'][-1]['spawning_biomass'],value['spawning_biomass_per_recruit'],1e-10)
        self.close(projected['years'][-1]['total_catch_biomass'],value['total_yield_per_recruit'],1e-10)
        twice=cs.per_recruit(m,f,[2*x for x in w],matr,.25,.5)
        self.close(twice['total_yield_per_recruit'],2*value['total_yield_per_recruit'])
        self.close(cs.spawning_potential_ratio(m,f,w,matr,.25,.5),cs.spawning_potential_ratio(m,f,w,matr,.25,1))
        curve=cs.spr_curve(m,[[0,.5,1],[.2,1,.5]],[.6,.4],[0,.1,.5,1],w,matr,.25,.5)
        self.assertEqual(curve['spr'][0],1)
        self.assertEqual(curve['spr'],sorted(curve['spr'],reverse=True))
        curve['fishing_levels'][0]=999
        self.assertEqual(m,[.2]*3);self.assertEqual(f,[[.1,.2,.3],[.05,.1,.15]])

    def test_invalid_inputs(self):
        base=([.2],[[1]],[1],[2],[1],.4)
        invalid=[lambda: cs.equilibrium_numbers_per_recruit([1],1),
            lambda: cs.per_recruit([],[],[],[]),lambda: cs.per_recruit([.2],[[0,0]],[1],[1]),
            lambda: cs.per_recruit([.2],[[-1]],[1],[1]),lambda: cs.per_recruit([.2],[],[-1],[1]),
            lambda: cs.per_recruit([.2],[],[1],[2]),lambda: cs.per_recruit([.2],[],[1],[1],1.1),
            lambda: cs.per_recruit([.2],[],[1],[1],0,1.1),lambda: cs.per_recruit([0],[],[1],[0]),
            lambda: cs.spawning_potential_ratio([0],[[.2]],[1],[1]),lambda: cs.spawning_potential_ratio([.2],[],[1],[0]),
            lambda: cs.spawning_potential_ratio([.2],[],[1],[1],0,0),
            lambda: cs.spr_curve([.2],[[1]],[.5],[0,1],[1],[1]),
            lambda: cs.spr_curve([.2],[[1]],[-1],[0,1],[1],[1]),
            lambda: cs.spr_curve([.2],[[1]],[1],[],[1],[1]),
            lambda: cs.spr_curve([.2],[[1]],[1],[-1],[1],[1])]
        for kwargs in ({'target':0},{'target':1.1},{'fishing_upper':0},{'fishing_lower':-1},
                       {'spr_tolerance':0},{'spr_tolerance':1},{'fishing_tolerance':0},
                       {'max_iterations':0},{'max_iterations':1.5},{'max_iterations':True}):
            args=list(base);changes=dict(kwargs)
            if 'target' in changes: args[-1]=changes.pop('target')
            invalid.append(lambda args=args,changes=changes: cs.solve_spr_target(*args,**changes))
        for fn in invalid:
            with self.assertRaises(ValueError): fn()
        for bad in (True,[],1j,'1'):
            with self.assertRaises(ValueError): cs.equilibrium_numbers_per_recruit([bad])

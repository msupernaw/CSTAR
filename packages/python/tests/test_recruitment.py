import csv
import math
from pathlib import Path
import unittest
import cstar as cs

FIXTURES = Path(__file__).resolve().parents[3]/'tests/fixtures'


class RecruitmentTests(unittest.TestCase):
    def test_shared_fixtures(self):
        for filename in ('recruitment.csv','recruitment_invalid.csv'):
            with (FIXTURES/filename).open() as stream:
                for row in csv.DictReader(stream):
                    name = row['routine']
                    args = [float(row[f'arg{i}']) for i in range(1,5) if row[f'arg{i}']]
                    with self.subTest(name=name,args=args):
                        if filename.endswith('_invalid.csv'):
                            with self.assertRaises(ValueError):
                                getattr(cs,name)(*args)
                        else:
                            expected = float(row['expected'])
                            actual = getattr(cs,name)(*args)
                            self.assertTrue(math.isfinite(actual) and actual >= 0)
                            self.assertLessEqual(abs(actual-expected),1e-323+1e-12*abs(expected))

    def test_equilibrium_and_parameterizations(self):
        r0, phi0 = 100, 5
        s0 = r0*phi0
        for h in (.2,.3,.75,.99,math.nextafter(1.0,0.0)):
            self.assertAlmostEqual(cs.beverton_holt_steepness(r0,phi0,h,s0),r0)
            self.assertAlmostEqual(cs.beverton_holt_steepness(r0,phi0,h,.2*s0),h*r0)
        for h in (.2,.3,.75,1,2):
            a = math.log(5*h)/.8
            self.assertAlmostEqual(cs.ricker_steepness(r0,phi0,h,s0),r0)
            self.assertAlmostEqual(cs.ricker_steepness(r0,phi0,h,.2*s0),h*r0)
            for s in (0,1,50,100,500,1000):
                self.assertAlmostEqual(cs.ricker(math.exp(a)/phi0,a/s0,s),cs.ricker_equilibrium(r0,phi0,a,s))
                self.assertAlmostEqual(cs.ricker_equilibrium(r0,phi0,a,s),cs.ricker_steepness(r0,phi0,h,s))
        for h in (.3,.75,.99):
            alpha, beta = 4*h*r0/(5*h-1),s0*(1-h)/(5*h-1)
            for s in (0,1,50,100,500,1000):
                self.assertAlmostEqual(cs.beverton_holt(alpha,beta,s),cs.beverton_holt_steepness(r0,phi0,h,s))

    def test_reductions_limits_and_units(self):
        for s in (0,.1,1,10,100):
            self.assertAlmostEqual(cs.shepherd(2,50,1,s),cs.beverton_holt(100,50,s))
            self.assertAlmostEqual(cs.deriso(2,.1,-1,s),cs.beverton_holt(20,10,s))
            self.assertAlmostEqual(cs.deriso(2,.1,0,s),cs.ricker(2,.1,s))
            for c in (-1e-10,1e-10):
                self.assertAlmostEqual(cs.deriso(2,.1,c,s),cs.ricker(2,.1,s),places=7)
            self.assertAlmostEqual(cs.beverton_holt_dep(100,50,1,s),cs.beverton_holt(100,50,s))
            self.assertAlmostEqual(cs.beverton_holt_steepness(100,5,.2,s),s/5)
            self.assertAlmostEqual(cs.ricker_steepness(100,5,.2,s),s/5)
            self.assertAlmostEqual(cs.beverton_holt(100,50,s),cs.beverton_holt(100,500,s*10))
            self.assertAlmostEqual(cs.ricker(2,.1,s),cs.ricker(.2,.01,s*10))
        self.assertAlmostEqual(cs.beverton_holt_dep(100,100,2,10),50)
        for model in (lambda s: cs.beverton_holt(100,50,s),lambda s: cs.beverton_holt_dep(100,100,2,s)):
            values = [model(s) for s in range(100)]
            self.assertEqual(values,sorted(values))
            self.assertTrue(all(0 <= x <= 100 for x in values))
        self.assertGreater(cs.ricker(2,.1,10),cs.ricker(2,.1,20))

    def test_types_and_integration(self):
        for value in (True,[],complex(1),'1',10**1000):
            with self.assertRaises(ValueError):
                cs.constant_recruitment(value)
        spawning = sum(1000*cs.length_weight(cs.von_bertalanffy(100,.2,0,age),.01,3)*
                       cs.maturity_logistic95(age,3,6) for age in range(1,11))
        self.assertTrue(spawning > 0 and math.isfinite(cs.beverton_holt(1000,spawning,spawning)))
        self.assertAlmostEqual(cs.beverton_holt(1000,spawning,spawning),500)

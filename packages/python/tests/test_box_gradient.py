import math
import unittest
import cstar as cs
import test_observations as obs


class BoxGradientTests(unittest.TestCase):
    def test_references(self):
        results={}
        for r in obs.rows('box_gradient_cases.csv'):
            args=[obs.vec(r[k]) for k in ('parameters','gradient','lower','upper')]+[float(r['gradient_tolerance'])]
            with self.subTest(case=r['case']):
                if r['status']=='error':
                    with self.assertRaises(ValueError):cs.box_gradient_diagnostics(*args)
                else:results[r['case']]=cs.box_gradient_diagnostics(*args)
        for r in obs.rows('box_gradient_expected.csv'):
            with self.subTest(case=r['case'],field=r['field']):
                value=results[r['case']][r['field']]
                values=value if isinstance(value,list) else [value]
                expected=r['expected'].split('|')
                self.assertEqual(values,[v=='true' for v in expected] if all(v in ('true','false') for v in expected) else obs.vec(r['expected']))

    def test_convex_objective_and_domains(self):
        # f(x)=(x-target)^2 on [0,1]; exact minimizer is the clipped target.
        for target in (-2,0,.25,.5,1,3):
            optimum=min(1,max(0,target))
            for x in (0,.25,.5,.75,1):
                g=2*(x-target);r=cs.box_gradient_diagnostics([x],[g],[0],[1],0)
                self.assertEqual(r['stationary'],x==optimum)
                self.assertLessEqual(r['kkt_inf_norm'],r['gradient_inf_norm'])
                if not r['stationary']:
                    direction=-math.copysign(1,r['kkt_gradient'][0]);next_x=x+direction*1e-6
                    self.assertTrue(0<=next_x<=1)
                    self.assertLess((next_x-target)**2,(x-target)**2)
        p=[0,1,2];g=[2,-4,-4];lower=[0,-2,2];upper=[2,1,2]
        r=cs.box_gradient_diagnostics(p,g,lower,upper,0)
        self.assertTrue(r['stationary']);self.assertEqual(r['gradient_inf_norm'],4)
        r['parameters'][0]=99;r['gradient'][0]=99;r['lower'][0]=99;r['upper'][0]=99
        self.assertEqual((p,g,lower,upper),([0,1,2],[2,-4,-4],[0,-2,2],[2,1,2]))
        # A stationary maximum of -x^2 is not certified as a minimum.
        self.assertTrue(cs.box_gradient_diagnostics([0],[0],[-1],[1],0)['stationary'])
        for index in range(4):
            args=[[0],[0],[-1],[1]];args[index]=[True]
            with self.assertRaises(ValueError):cs.box_gradient_diagnostics(*args)
        with self.assertRaises(ValueError):cs.box_gradient_diagnostics([0],[0],[-1],[1],True)

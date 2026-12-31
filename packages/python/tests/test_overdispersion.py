import math
import unittest
import cstar as cs
import test_observations as obs
rows,vec=obs.rows,obs.vec


class OverdispersionTests(unittest.TestCase):
    close=obs.ObservationTests.close

    def test_references(self):
        results={}
        for r in rows('dirichlet_multinomial_cases.csv'):
            c,p=vec(r['counts']),vec(r['probabilities']);t=float(r['concentration'])
            with self.subTest(case=r['case']):
                if r['expected_nll']=='error':
                    with self.assertRaises(ValueError):cs.dirichlet_multinomial_nll(c,p,t)
                else:
                    e=float(r['expected_nll']);self.close(cs.dirichlet_multinomial_nll(c,p,t),e,1e-323 if 0<e<1e-100 else 1e-7)
                if r['diagnostics']=='yes':results[r['case']]=cs.dirichlet_multinomial_residuals(c,p,t)
                else:
                    with self.assertRaises(ValueError):cs.dirichlet_multinomial_residuals(c,p,t)
        for r in rows('dirichlet_multinomial_expected.csv'):
            with self.subTest(case=r['case'],field=r['field']):self.close(results[r['case']][r['field']],vec(r['expected']))
        for r in rows('dirichlet_multinomial_ess.csv'):
            args=[float(r[k]) for k in ('sample_size','concentration')]
            if r['expected']=='error':
                with self.assertRaises(ValueError):cs.dirichlet_multinomial_effective_sample_size(*args)
            else:self.close(cs.dirichlet_multinomial_effective_sample_size(*args),float(r['expected']))

    def test_properties(self):
        c,p=[2,3,5],[.2,.3,.5]
        for t in [.001,.1,1,10,1e4,1e12,1e308]:
            self.close(cs.dirichlet_multinomial_nll(c,p,t),cs.dirichlet_multinomial_nll(c[::-1],p[::-1],t))
            d=cs.dirichlet_multinomial_residuals(c,p,t)
            self.assertGreaterEqual(d['effective_sample_size'],1);self.assertLessEqual(d['effective_sample_size'],10)
            self.close(d['count_variances'],[10*q*(1-q)*d['variance_inflation'] for q in p])
        self.close(cs.dirichlet_multinomial_nll(c,p,1e12),cs.multinomial_nll(c,p),1e-9)
        self.close(cs.dirichlet_multinomial_nll(c,p,1e308),cs.multinomial_nll(c,p))
        self.close(cs.dirichlet_multinomial_nll(c,p,10),cs.dirichlet_multinomial_nll(c+[0],p+[0],10))
        # Marginal category aggregation: summing fine-cell probabilities equals a coarser DM.
        for t in [.1,2,20]:
            total=math.fsum(math.exp(-cs.dirichlet_multinomial_nll([x,3-x,2],[.2,.3,.5],t)) for x in range(4))
            self.close(total,math.exp(-cs.dirichlet_multinomial_nll([3,2],[.5,.5],t)))
            probability=math.fsum(math.exp(-cs.dirichlet_multinomial_nll([x,y,5-x-y],p,t)) for x in range(6) for y in range(6-x))
            self.close(probability,1)
        # A single draw has a categorical distribution independent of concentration.
        for t in [1e-308,.1,1,1e308]:
            self.close(cs.dirichlet_multinomial_nll([0,1,0],p,t),-math.log(.3))
        self.assertEqual(c,[2,3,5]);self.assertEqual(p,[.2,.3,.5])

    def test_types(self):
        for bad in (True,[],1j,'1',None):
            with self.assertRaises(ValueError):cs.dirichlet_multinomial_nll([1],[1],bad)
            with self.assertRaises(ValueError):cs.dirichlet_multinomial_effective_sample_size(bad,1)
            with self.assertRaises(ValueError):cs.dirichlet_multinomial_residuals([1],[1],bad)

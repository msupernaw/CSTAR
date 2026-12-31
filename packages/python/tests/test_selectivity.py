import csv
import math
from pathlib import Path
import unittest
import cstar as cs

FIXTURES=Path(__file__).resolve().parents[3]/'tests/fixtures'


def vector(text):
    return [float(x) for x in text.split('|')] if text else []


class SelectivityTests(unittest.TestCase):
    def close(self,actual,expected):
        self.assertTrue(math.isfinite(actual) and actual >= 0)
        self.assertLessEqual(abs(actual-expected),1e-323+1e-12*abs(expected))

    def test_scalar_fixtures(self):
        for filename in ('selectivity.csv','selectivity_invalid.csv'):
            with (FIXTURES/filename).open() as stream:
                for row in csv.DictReader(stream):
                    args=[float(row[f'arg{i}']) for i in range(1,6) if row[f'arg{i}']]
                    with self.subTest(name=row['routine'],args=args):
                        if filename.endswith('_invalid.csv'):
                            with self.assertRaises(ValueError):
                                getattr(cs,row['routine'])(*args)
                        else:
                            actual=getattr(cs,row['routine'])(*args)
                            self.close(actual,float(row['expected']))
                            self.assertLessEqual(actual,1)

    def test_vector_fixtures(self):
        with (FIXTURES/'selectivity_vectors.csv').open() as stream:
            for row in csv.DictReader(stream):
                values=vector(row['values'])
                fn=(lambda: cs.normalize_selectivity(values)) if row['routine']=='normalize_selectivity' else (
                    lambda: cs.selectivity_tabulated(float(row['x']),vector(row['knots']),values,row['extrapolation']))
                with self.subTest(row=row):
                    if row['expected']=='error':
                        with self.assertRaises(ValueError): fn()
                    else:
                        actual=fn()
                        actual=actual if isinstance(actual,list) else [actual]
                        expected=vector(row['expected'])
                        self.assertEqual(len(actual),len(expected))
                        for a,e in zip(actual,expected): self.close(a,e)

    def test_shapes_and_equivalence(self):
        ascending=[cs.selectivity_logistic(x,5,.7) for x in range(-10,21)]
        self.assertEqual(ascending,sorted(ascending))
        for x in range(-10,21):
            self.close(cs.selectivity_logistic(x,5,.7),cs.maturity_logistic(x,5,.7))
            self.close(cs.selectivity_logistic95(x,5,10),cs.selectivity_logistic(x,5,math.log(19)/5))
            self.close(cs.selectivity_normal(x,5,2),cs.selectivity_double_normal(x,5,2,2))
            self.close(cs.selectivity_normal(5-x,5,2),cs.selectivity_normal(5+x,5,2))
            self.close(cs.selectivity_double_logistic(x,-2,1,2,1),cs.selectivity_double_logistic(-x,-2,1,2,1))
        self.close(cs.selectivity_normal(5,5,2),1)
        self.close(cs.selectivity_double_normal(5,5,1,3),1)
        self.close(cs.selectivity_double_normal(4,5,1,3),cs.selectivity_double_normal(8,5,1,3))
        self.close(cs.selectivity_logistic95(10,5,10),.95)
        self.assertGreater(cs.selectivity_double_logistic(40,0,1,0,1),0)

    def test_grid_and_normalization(self):
        grid=[4,0,2,2,-1]
        curve=lambda x: cs.selectivity_double_logistic(x,0,1,4,1)
        raw=cs.selectivity_on_grid(grid,curve)
        self.assertEqual(raw,[curve(x) for x in grid])
        self.assertLess(max(raw),1)
        scaled=cs.selectivity_on_grid(grid,curve,normalize=True)
        self.assertEqual(max(scaled),1)
        for actual,expected in zip(scaled,[x/max(raw) for x in raw]): self.close(actual,expected)
        self.assertEqual(grid,[4,0,2,2,-1])
        self.assertEqual(raw,[curve(x) for x in grid])
        self.assertEqual(cs.selectivity_on_grid([0,1],lambda x: 0),[0,0])
        self.assertEqual(cs.normalize_selectivity([2,4,1]),[.5,1,.25])
        self.assertEqual(cs.selectivity_on_grid([1,2],lambda x: cs.selectivity_normal(x,0,1),True)[0],1)
        for grid,evaluator,flag in [([],curve,False),([math.nan],curve,False),([0],None,False),
                                    ([0],lambda x: -1,False),([0],lambda x: math.nan,False),
                                    ([0],lambda x: math.inf,False),([0],lambda x: True,False),
                                    ([0],lambda x: [1],False),([0],lambda x: 0,True),([0],curve,1)]:
            with self.assertRaises(ValueError): cs.selectivity_on_grid(grid,evaluator,flag)
        for value in (True,[],complex(1),'1',10**1000):
            with self.assertRaises(ValueError): cs.selectivity_normal(value,0,1)

    def test_table_contract_and_scale(self):
        knots,values=[0,1,2],[2,4,0]
        for x,expected in zip(knots,values): self.assertEqual(cs.selectivity_tabulated(x,knots,values),expected)
        self.assertEqual(cs.selectivity_tabulated(0,knots,values,'zero'),2)
        self.assertEqual(cs.selectivity_tabulated(-1,knots,values,'zero'),0)
        for x in (-1,0,.25,1,1.75,2,3):
            self.close(cs.selectivity_tabulated(x,knots,values),cs.selectivity_tabulated(x*10,[0,10,20],values))
            self.close(cs.selectivity_logistic(x,1,2),cs.selectivity_logistic(x*10,10,.2))
            self.close(cs.selectivity_normal(x,1,2),cs.selectivity_normal(x*10,10,20))
        self.assertEqual(knots,[0,1,2]); self.assertEqual(values,[2,4,0])
        for bad in ([True,1],[[0],1],['0',1]):
            with self.assertRaises(ValueError): cs.selectivity_tabulated(0,bad,[0,1])
            with self.assertRaises(ValueError): cs.normalize_selectivity(bad)

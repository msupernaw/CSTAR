import csv
import math
from pathlib import Path
import unittest
import cstar as cs

FIXTURES = Path(__file__).resolve().parents[3] / 'tests/fixtures'


def cases(filename):
    with (FIXTURES / filename).open() as stream:
        for row in csv.DictReader(stream):
            args = [float(row[f'arg{i}']) for i in range(1, 8) if row[f'arg{i}']]
            yield row['routine'], args, row['expected']


class LifeHistoryTests(unittest.TestCase):
    def test_independent_fixtures(self):
        for name, args, expected in cases('life_history.csv'):
            with self.subTest(routine=name, args=args):
                actual = getattr(cs, name)(*args)
                expected = float(expected)
                atol = 1e-300 if name.endswith('_length_probability') else 1e-12
                self.assertTrue(math.isfinite(actual))
                self.assertLessEqual(abs(actual-expected), atol+1e-12*abs(expected))

    def test_invalid_fixtures(self):
        for name, args, _ in cases('life_history_invalid.csv'):
            with self.subTest(routine=name, args=args):
                with self.assertRaises(ValueError):
                    getattr(cs, name)(*args)

    def test_round_trips_and_limits(self):
        for age in (0, .01, 1, 5, 20):
            length = cs.von_bertalanffy(100, .2, 0, age)
            self.assertAlmostEqual(cs.von_bertalanffy_age(100,.2,0,length), age)
            self.assertAlmostEqual(cs.von_bertalanffy_update(100,.2,length,1),
                                   cs.von_bertalanffy(100,.2,0,age+1))
            weight = cs.length_weight(length,.01,3)
            self.assertAlmostEqual(cs.weight_length(weight,.01,3),length)
            self.assertAlmostEqual(cs.mortality_from_survival(cs.survival(.2,age+1),age+1), .2)
        for age in (-10,0,10):
            self.assertAlmostEqual(cs.richards_growth(100,.2,0,1,age), cs.logistic_growth(100,.2,0,age))
            self.assertAlmostEqual(cs.richards_growth(100,.2,0,1e-9,age),cs.gompertz_growth(100,.2,0,age), places=6)
        for b in (-2,0,1e-12,2):
            lengths = [cs.schnute_growth(10,20,0,10,.2,b,t) for t in range(11)]
            self.assertEqual(lengths,sorted(lengths))
            self.assertTrue(all(10 <= x <= 20 for x in lengths))

    def test_age_length_keys(self):
        key = cs.age_length_key([10,20],[1,2],[-math.inf,10,20,math.inf])
        self.assertEqual((len(key),len(key[0])),(2,3))
        for row in key:
            self.assertAlmostEqual(sum(row),1)
            self.assertTrue(all(0 <= p <= 1 for p in row))
        key = cs.age_length_key([10,20],[.2,.5],[0,10,20,math.inf],'lognormal')
        for row in key:
            self.assertAlmostEqual(sum(row),1)
        self.assertLess(sum(cs.age_length_key([10],[1],[10,11])[0]), .5)
        invalid = [([],[],[0,1]), ([10],[1,2],[0,1]), ([10],[0],[0,1]),
                   ([10],[1],[0,2,1]), ([10],[1],[0,0]), ([10],[1],[0,1],'bad'),
                   ([10],[1],[-1,1],'lognormal')]
        for args in invalid:
            with self.assertRaises(ValueError):
                cs.age_length_key(*args)
        for value in (True, [], '1', complex(1)):
            with self.assertRaises(ValueError):
                cs.length_weight(value,1,3)

    def test_composed_life_history(self):
        eggs = []
        for age in range(11):
            size = cs.von_bertalanffy(100,.2,0,age)
            eggs.append(cs.allometric_fecundity(size,2,3)*cs.maturity_logistic95(age,3,6))
        self.assertEqual(eggs,sorted(eggs))
        self.assertEqual(eggs[0],0)

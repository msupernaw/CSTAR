import csv
import math
from pathlib import Path
import unittest
from cstar import von_bertalanffy


class GrowthTests(unittest.TestCase):
    def test_fixtures(self):
        fixture = Path(__file__).resolve().parents[3] / 'tests/fixtures/von_bertalanffy.csv'
        with fixture.open() as stream:
            for row in csv.DictReader(stream):
                v = {k: float(x) for k, x in row.items()}
                actual = von_bertalanffy(*(v[k] for k in ('linf', 'k', 't0', 'age')))
                self.assertTrue(math.isfinite(actual))
                self.assertLessEqual(abs(actual-v['expected']), 1e-12+1e-12*abs(v['expected']))

    def test_domains(self):
        for args in [(0, 1, 0, 1), (-1, 1, 0, 1), (100, -1, 0, 1),
                     (100, 1, 0, -1), (math.inf, 1, 0, 1), (100, math.nan, 0, 1),
                     ([100], 1, 0, 1), (True, 1, 0, 1)]:
            with self.assertRaises(ValueError):
                von_bertalanffy(*args)

    def test_growth_properties(self):
        lengths = [von_bertalanffy(100, .2, 0, age) for age in range(100)]
        self.assertEqual(lengths, sorted(lengths))
        self.assertTrue(all(0 <= x <= 100 for x in lengths))

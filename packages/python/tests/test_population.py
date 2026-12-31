import csv
import math
from pathlib import Path
import unittest
import cstar as cs

FIXTURES=Path(__file__).resolve().parents[3]/'tests/fixtures'


def vector(text):
    return [] if text in ('','~') else [float(x) for x in text.split('|')]


def matrix(text):
    return [] if text in ('','~') else [vector(row) for row in text.split(';')]


def flattened(value):
    if isinstance(value,list):
        return [x for row in value for x in flattened(row)]
    return [value]


class PopulationTests(unittest.TestCase):
    def close(self,actual,expected,atol=1e-323):
        actual,expected=flattened(actual),flattened(expected)
        self.assertEqual(len(actual),len(expected))
        for a,e in zip(actual,expected):
            self.assertTrue(math.isfinite(a) and a >= 0)
            self.assertLessEqual(abs(a-e),atol+1e-12*abs(e))

    def test_scalar_fixtures(self):
        for filename in ('population.csv','population_invalid.csv'):
            with (FIXTURES/filename).open() as stream:
                for row in csv.DictReader(stream):
                    args=[float(row[f'arg{i}']) for i in range(1,6) if row[f'arg{i}']]
                    with self.subTest(row=row):
                        if filename.endswith('_invalid.csv'):
                            with self.assertRaises(ValueError): getattr(cs,row['routine'])(*args)
                        else: self.close(getattr(cs,row['routine'])(*args),float(row['expected']))

    def test_projection_fixtures(self):
        projections={}
        with (FIXTURES/'population_scenarios.csv').open() as stream:
            for row in csv.DictReader(stream):
                n=vector(row['numbers']);m=vector(row['natural']);f=matrix(row['fishing'])
                w=vector(row['weights']);mat=vector(row['maturity']);r=vector(row['recruitments'])
                plus=row['plus_group']=='1'
                result=cs.project_population(n,m,f,w,mat,r,float(row['spawn_time']),float(row['female_fraction']),plus)
                projections[row['case']]=result
                self.assertEqual(len(result['numbers']),len(r)+1)
                self.assertTrue(all(len(values)==len(n) for values in result['numbers']))
                for year,step in enumerate(result['years']):
                    for field in ('catch_numbers','catch_biomass'):
                        self.assertEqual(len(step[field]),len(f))
                        self.assertTrue(all(len(values)==len(n) for values in step[field]))
                    for age in range(len(n)):
                        self.close(step['survivors'][age]+step['natural_deaths'][age]+
                                   sum(values[age] for values in step['catch_numbers']),step['numbers_at_start'][age],1e-12)
                    self.close(sum(step['numbers_next'])+step['terminal_outflow'],sum(step['survivors'])+r[year],1e-12)
                    combined=sum(cs.baranov_catch_numbers(step['numbers_at_start'][a],sum(row[a] for row in f),
                                 step['total_mortality'][a],1) for a in range(len(n)))
                    self.close(step['total_catch_numbers'],combined,1e-12)
                    self.close(step['total_catch_biomass'],sum(step['catch_numbers'][j][a]*w[a]
                               for j in range(len(f)) for a in range(len(n))),1e-12)
                self.assertEqual(n,vector(row['numbers']))
        with (FIXTURES/'population_expected.csv').open() as stream:
            for row in csv.DictReader(stream):
                result=projections[row['case']];year=int(row['year'])
                actual=result['numbers'] if year==-1 else result['years'][year][row['field']]
                with self.subTest(case=row['case'],year=year,field=row['field']):
                    self.close(actual,matrix(row['expected']))

    def test_competing_mortality(self):
        for n in (0,100,1e6):
            for m in (0,.2,1):
                for f in ([],[0,0],[.1,.2]):
                    for dt in (0,.1,1,5):
                        part=cs.mortality_partition(n,m,f,dt)
                        self.close(part['survivors']+part['natural_deaths']+sum(part['fleet_catch_numbers']),n,1e-12)
                        self.close(sum(part['fleet_catch_numbers']),cs.baranov_catch_numbers(n,sum(f),part['total_mortality'],dt),1e-12)
        self.close(cs.fishing_mortality_at_age([.1,.2],[[1,0,2],[0,1,2]]),[[.1,0,.2],[0,.2,.4]])
        self.assertEqual(cs.fishing_mortality_at_age([],[]),[])
        self.close(cs.baranov_catch_numbers(100,.2,.5,1),cs.baranov_catch_numbers(100,.1,.25,2))
        self.close(cs.advance_numbers_at_age([80],[math.log(2)],10),[50])
        self.close(cs.advance_numbers_at_age([80],[math.log(2)],10,False),[10])
        self.close(cs.population_biomass([100,50],[1,2]),200)
        self.close(cs.spawning_biomass([100,50],[1,2],[.5,1],[0,0],0,.5),75)
        self.close(cs.spawning_biomass([100,50],[1,2],[.5,1],[.2,.4],1),
                   cs.population_biomass([cs.survivors_at_time(100,.2,1),cs.survivors_at_time(50,.4,1)],[.5,2]))

    def test_invalid_structures(self):
        invalid=[lambda: cs.total_mortality(-1,[]),lambda: cs.total_mortality(0,[-1]),
                 lambda: cs.total_mortality(1e308,[1e308]),lambda: cs.total_mortality(0,[math.nan]),
                 lambda: cs.mortality_partition(-1,0,[],1),lambda: cs.mortality_partition(1,0,[math.inf],0),
                 lambda: cs.fishing_mortality_at_age([1],[]),lambda: cs.fishing_mortality_at_age([1],[[]]),
                 lambda: cs.fishing_mortality_at_age([1,1],[[1],[1,2]]),
                 lambda: cs.fishing_mortality_at_age([1],[[-1]]),lambda: cs.fishing_mortality_at_age([1e308],[[1e308]]),
                 lambda: cs.advance_numbers_at_age([],[],0),lambda: cs.advance_numbers_at_age([1],[0,0],0),
                 lambda: cs.advance_numbers_at_age([1],[0],-1),lambda: cs.advance_numbers_at_age([1],[0],0,1),
                 lambda: cs.advance_numbers_at_age([1e308],[0],1e308),
                 lambda: cs.population_biomass([1],[]),lambda: cs.population_biomass([1e308],[1e308]),
                 lambda: cs.spawning_biomass([1],[1],[2],[0],0),
                 lambda: cs.spawning_biomass([1],[1],[1],[0],1.1),
                 lambda: cs.spawning_biomass([1],[1],[1],[0],0,1.1),
                 lambda: cs.spawning_biomass([1],[1],[1],[-1],0,0),
                 lambda: cs.annual_population_step([1],[0],[[0,0]],[1],[1],0),
                 lambda: cs.annual_population_step([1],[0],[],[1],[2],0),
                 lambda: cs.annual_population_step([1],[0],[],[1],[1],0,0,1,1),
                 lambda: cs.project_population([1],[0],[],[1],[1],[]),
                 lambda: cs.project_population([1],[0],[],[1],[1],[0,-1])]
        for fn in invalid:
            with self.assertRaises(ValueError): fn()
        for value in (True,[],1j,'1',10**1000):
            with self.assertRaises(ValueError): cs.survivors_at_time(value,0,1)

    def test_projection_copying(self):
        n=[100,50];f=[[.1,.2]]
        result=cs.project_population(n,[.1,.1],f,[1,2],[0,1],[10,10])
        self.assertEqual(n,[100,50]);self.assertEqual(f,[[.1,.2]])
        expected=result['numbers'][1][0]
        result['years'][0]['numbers_next'][0]=999
        self.assertEqual(result['numbers'][1][0],expected)
        self.assertEqual(result['years'][1]['numbers_at_start'][0],expected)

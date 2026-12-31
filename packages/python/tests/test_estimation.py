import math
import unittest
import cstar as cs
import test_observations as obs


def labels(text):return [] if text=='~' else text.split('|')


class EstimationTests(unittest.TestCase):
    close=obs.ObservationTests.close

    def test_transform_references(self):
        for r in obs.rows('estimation_transforms.csv'):
            args=[float(r['value'])]
            if r['lower']!='~':args.extend([float(r['lower']),float(r['upper'])])
            with self.subTest(row=r):
                f=getattr(cs,r['routine'])
                if r['expected']=='error':
                    with self.assertRaises(ValueError):f(*args)
                else:self.close(f(*args),float(r['expected']),1e-323)

    def test_objective_references(self):
        for r in obs.rows('estimation_objectives.csv'):
            n,c=labels(r['names']),obs.vec(r['contributions']);args=[n,c]
            if r['weights']!='default':args.append(obs.vec(r['weights']))
            with self.subTest(case=r['case']):
                if r['expected_total']=='error':
                    with self.assertRaises(ValueError):cs.assemble_objective(*args)
                else:
                    value=cs.assemble_objective(*args)
                    self.assertEqual(value['names'],n);self.close(value['contributions'],c)
                    self.close(value['weights'],[1]*len(c) if len(args)==2 else args[2])
                    self.close(value['weighted_contributions'],obs.vec(r['expected_weighted']),1e-323)
                    self.close(value['total'],float(r['expected_total']),1e-323)

    def test_identities(self):
        for u in [-5,-1,0,1,5]:
            self.close(cs.inverse_positive_transform(cs.positive_transform(u)),u)
            self.close(cs.inverse_bounded_transform(cs.bounded_transform(u,-2,5),-2,5),u)
            h=1e-5
            derivative=(cs.bounded_transform(u+h,-2,5)-cs.bounded_transform(u-h,-2,5))/(2*h)
            self.close(math.log(derivative),cs.bounded_log_jacobian(u,-2,5),1e-8)
            derivative=(cs.positive_transform(u+h)-cs.positive_transform(u-h))/(2*h)
            self.close(math.log(derivative),cs.positive_log_jacobian(u),1e-8)
        for value in [.01,.1,1,100]:self.close(cs.positive_transform(cs.inverse_positive_transform(value)),value)
        self.close(cs.inverse_bounded_transform(math.nextafter(1,0),0,1),36.736800569677101,1e-12)
        self.assertEqual(cs.bounded_transform(0,-1e308,1e308),0)
        # Zero weight disables a valid impossible-event NLL, but does not accept invalid input.
        self.assertEqual(cs.assemble_objective(['a'],[math.inf],[0])['total'],0)
        n=['survey','ages'];c=[-2,5];w=[1,.5];value=cs.assemble_objective(n,c,w)
        self.close(value['total'],.5);value['names'][0]='changed';value['contributions'][0]=999;value['weights'][0]=999
        self.assertEqual(n,['survey','ages']);self.assertEqual(c,[-2,5]);self.assertEqual(w,[1,.5])
        self.close(cs.assemble_objective(n[::-1],c[::-1],w[::-1])['total'],.5)

    def test_types(self):
        for bad in (True,[],1j,'1',None):
            with self.assertRaises(ValueError):cs.positive_transform(bad)
            with self.assertRaises(ValueError):cs.bounded_transform(0,bad,1)
            with self.assertRaises(ValueError):cs.assemble_objective(['a'],[bad])
        for names in ('survey',[1],['']):
            with self.assertRaises(ValueError):cs.assemble_objective(names,[1])

    def test_synthetic_recovery(self):
        import importlib.util
        path=obs.ROOT/'examples/estimation.py'
        spec=importlib.util.spec_from_file_location('cstar_estimation_example',path)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        result=module.run_estimation_example()
        self.close(result['catchability'],.02,1e-7);self.close(result['midpoint'],3,1e-5)
        self.assertEqual(result['objective']['names'],['survey_index','age_composition'])

import math
import unittest
import cstar as cs
import test_observations as obs


def field(value,key):
    for k in key.split('.'):value=value[k]
    return value


class StochasticRecruitmentTests(unittest.TestCase):
    close=obs.ObservationTests.close

    def test_path_references(self):
        results={}
        for r in obs.rows('stochastic_recruitment_paths.csv'):
            args=[obs.vec(r['innovations']),float(r['sigma']),float(r['rho']),r['initialization'],float(r['initial'])]
            b=obs.vec(r['baseline'])
            with self.subTest(case=r['case']):
                if r['expected']=='error':
                    with self.assertRaises(ValueError):cs.recruitment_deviation_path(*args)
                    with self.assertRaises(ValueError):cs.stochastic_recruitment(b,*args,r['parameterization'])
                else:
                    p=cs.recruitment_deviation_path(*args);v=cs.stochastic_recruitment(b,*args,r['parameterization'])
                    self.assertEqual(p,v['path']);results[r['case']]=v
        for r in obs.rows('stochastic_recruitment_path_expected.csv'):
            value=field(results[r['case']],r['field'])
            with self.subTest(case=r['case'],field=r['field']):
                if r['field'] in ('parameterization','path.initialization'):self.assertEqual(value,r['expected'])
                else:self.close(value,obs.vec(r['expected']),1e-323 if r['field'] in ('recruitment','baseline','path.innovation_sds','path.marginal_variances') else 1e-12)

    def test_density_references(self):
        results={}
        for r in obs.rows('stochastic_recruitment_nll.csv'):
            args=[obs.vec(r['deviations']),float(r['sigma']),float(r['rho']),r['initialization'],float(r['initial'])]
            with self.subTest(case=r['case']):
                if r['expected']=='error':
                    with self.assertRaises(ValueError):cs.recruitment_deviation_diagnostics(*args)
                    with self.assertRaises(ValueError):cs.recruitment_deviation_nll(*args)
                else:
                    v=cs.recruitment_deviation_diagnostics(*args);results[r['case']]=v
                    self.close(v['total_nll'],float(r['expected']))
                    self.close(cs.recruitment_deviation_nll(*args),v['total_nll'])
        for r in obs.rows('stochastic_recruitment_nll_expected.csv'):
            value=field(results[r['case']],r['field'])
            with self.subTest(case=r['case'],field=r['field']):
                if r['field']=='path.initialization':self.assertEqual(value,r['expected'])
                else:self.close(value,obs.vec(r['expected']),1e-323 if r['field'] in ('path.innovation_sds','path.marginal_variances') else 1e-10)

    def test_scaling_references(self):
        for r in obs.rows('stochastic_recruitment_scaling.csv'):
            args=[obs.vec(r[k]) for k in ('baseline','deviations','means','variances')]+[r['parameterization']]
            with self.subTest(case=r['case']):
                if r['expected']=='error':
                    with self.assertRaises(ValueError):cs.apply_recruitment_deviations(*args)
                else:self.close(cs.apply_recruitment_deviations(*args),obs.vec(r['expected']),1e-323)

    def test_process_identities(self):
        z=[1,-.5,0,2,-1];b=[500]*5;sigma=.3
        for rho in (0,.6,-.6):
            for mode,initial in (('stationary',0),('conditional',.7)):
                value=cs.stochastic_recruitment(b,z,sigma,rho,mode,initial);p=value['path']
                d=cs.recruitment_deviation_diagnostics(p['deviations'],sigma,rho,mode,initial)
                self.close(d['path']['standardized_innovations'],z)
                self.close(d['total_nll'],sum(cs.normal_nll(x,0,1) for x in z)+sum(math.log(x) for x in p['innovation_sds']))
                median=cs.stochastic_recruitment(b,z,sigma,rho,mode,initial,'median')['recruitment']
                self.close(median,[r*math.exp(v/2) for r,v in zip(value['recruitment'],p['marginal_variances'])])
                larger=cs.stochastic_recruitment([x*100 for x in b],z,sigma,rho,mode,initial)['recruitment']
                self.close(larger,[x*100 for x in value['recruitment']])
        independent=cs.recruitment_deviation_path(z,sigma)
        self.close(independent['deviations'],[sigma*x for x in z])
        self.close(cs.recruitment_deviation_nll(independent['deviations'],sigma),sum(cs.normal_nll(e,0,sigma) for e in independent['deviations']))
        self.assertEqual(cs.stochastic_recruitment(b,z,0,.6,'conditional',2)['recruitment'],b)
        zero=cs.stochastic_recruitment(b,z,sigma,.6,'conditional',0)
        shifted=cs.stochastic_recruitment(b,z,sigma,.6,'conditional',2)
        self.close(zero['recruitment'],shifted['recruitment'])
        self.assertNotEqual(zero['path']['deviations'],shifted['path']['deviations'])
        tiny=cs.recruitment_deviation_path([1],1e-160)
        self.assertGreater(tiny['deviations'][0],0)
        result=cs.stochastic_recruitment(b,z,sigma);result['baseline'][0]=999;result['path']['standardized_innovations'][0]=999
        self.assertEqual(z,[1,-.5,0,2,-1]);self.assertEqual(b,[500]*5)
        with self.assertRaises(ValueError):cs.stochastic_recruitment([500],z,sigma)

    def test_types(self):
        for bad in (True,[],1j,'1',None):
            with self.assertRaises(ValueError):cs.recruitment_deviation_path([bad],.3)
            with self.assertRaises(ValueError):cs.recruitment_deviation_path([0],bad)
            with self.assertRaises(ValueError):cs.recruitment_deviation_diagnostics([bad],.3)
            with self.assertRaises(ValueError):cs.apply_recruitment_deviations([bad],[0],[0],[0])
        with self.assertRaises(ValueError):cs.recruitment_deviation_path([0],.3,0,None)

    def test_projection_example(self):
        import importlib.util
        spec=importlib.util.spec_from_file_location('cstar_stochastic_projection_example',obs.ROOT/'examples/stochastic_recruitment.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        result=module.run_stochastic_projection()
        self.assertEqual(len(result['ar']['recruitment']),5)
        self.assertEqual(result['objective']['names'],['recruitment_process'])

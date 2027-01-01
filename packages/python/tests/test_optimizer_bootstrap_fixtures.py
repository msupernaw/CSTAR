import importlib.util
import math
import sys
import unittest
import cstar as cs
import test_observations as obs

class OptimizerBootstrapFixtureTests(unittest.TestCase):
    def test_simulation_and_independent_reduced_reference(self):
        before=set(sys.modules)
        spec=importlib.util.spec_from_file_location('cstar_optimizer_fixture_model',obs.ROOT/'examples/optimizers/python_fit.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        self.assertFalse({'scipy','numpy'} & (set(sys.modules)-before))
        model=module.Model();settings=obs.rows('optimizer_bootstrap_settings.csv')[0]
        names=('catchability','midpoint','mortality');point=[float(settings[k]) for k in names]
        datasets=module.bootstrap_datasets(model,point);self.assertEqual(len(datasets),199)
        oracle=obs.rows('optimizer_bootstrap_fit_expected.csv')
        for row in oracle:
            i=int(row['replicate']);parameters=[float(row[name]) for name in names]
            u=[math.log(parameters[0]),cs.inverse_bounded_transform(parameters[1],.5,5.5),math.log(parameters[2])]
            with self.subTest(replicate=i):
                value=datasets[i].objective(u)
                self.assertLess(abs(value['total']-float(row['objective'])),1e-8)
                self.assertEqual(len(value['names']),10)
                diagnostic=cs.box_gradient_diagnostics(u,datasets[i].gradient(u),module.LOWER,module.UPPER,1e-6)
                self.assertTrue(diagnostic['stationary'])
        for row in obs.rows('optimizer_bootstrap_summary_expected.csv'):
            j=int(row['parameter'])-1;method='percentile' if int(row['method'])==0 else 'basic'
            estimates=[float(r[names[j]]) for r in oracle]
            summary=cs.bootstrap_interval(point[j],estimates,[True]*199,.95,method)
            for field in ('bootstrap_mean','bias','standard_error','bias_mc_standard_error','lower','upper'):
                self.assertLess(abs(summary[field]-float(row[field])),1e-12)
        stress=module.Model([dict(r,observed_index=2.) for r in model.data]);row=obs.rows('optimizer_bootstrap_bound_expected.csv')[0]
        parameters=[float(row[name]) for name in names];u=[math.log(parameters[0]),cs.inverse_bounded_transform(parameters[1],.5,5.5),math.log(parameters[2])]
        g=stress.gradient(u);box=cs.box_gradient_diagnostics(u,g,module.LOWER,module.UPPER,1e-6)
        self.assertTrue(box['stationary']);self.assertTrue(box['active_lower'][2]);self.assertGreater(max(map(abs,g)),1e-4)
        self.assertLess(abs(stress.objective(u)['total']-float(row['objective'])),1e-8)
        original=model.data[0]['observed_index'];other=datasets[2].data[0]['observed_index'];datasets[1].data[0]['observed_index']=999
        self.assertEqual(model.data[0]['observed_index'],original);self.assertEqual(datasets[2].data[0]['observed_index'],other)

import importlib.util
import unittest
import test_observations as obs

class BootstrapCoverageTests(unittest.TestCase):
    def test_parametric_bootstrap_coverage_and_failures(self):
        spec=importlib.util.spec_from_file_location('cstar_bootstrap_coverage',obs.ROOT/'examples/bootstrap_coverage.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        value=module.run_bootstrap_coverage(verbose=False)
        self.assertEqual(len(value['summaries']),12)
        self.assertEqual(value['datasets'],122)
        self.assertEqual(value['attempted'],243878)
        self.assertEqual(value['failed'],0)
        self.assertEqual(value['failure_demo']['status'],'partial')
        self.assertEqual(value['insufficient_demo']['status'],'insufficient_success')

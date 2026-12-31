import importlib.util
import unittest
import test_observations as obs

class ProfileCoverageTests(unittest.TestCase):
    def test_exact_and_simulated_coverage(self):
        spec=importlib.util.spec_from_file_location('cstar_profile_coverage',obs.ROOT/'examples/profile_coverage.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        result=module.run_profile_coverage(verbose=False)
        self.assertEqual(len(result['summaries']),6)
        self.assertEqual(result['distinct_intervals'],122)
        self.assertLess(result['callback_evaluations'],122*100)

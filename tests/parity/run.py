"""Run native test suites against common expected results from the repository root."""
from pathlib import Path
import os
import subprocess
import sys

root = Path(__file__).resolve().parents[2]
env = dict(os.environ, PYTHONPATH=str(root / 'packages/python'))
# Keep Julia caches within the checkout for sandboxed and reproducible test runs.
env['JULIA_DEPOT_PATH'] = str(root / 'build/julia-depot')
commands = [
    ['cmake', '-S', 'packages/cpp', '-B', 'build/cpp'],
    ['cmake', '--build', 'build/cpp'],
    ['ctest', '--test-dir', 'build/cpp', '--output-on-failure'],
    [sys.executable, '-m', 'unittest', 'discover', '-s', 'packages/python/tests'],
    ['Rscript', 'packages/R/tests/test_growth.R'],
    ['julia', '--startup-file=no', '--project=packages/julia', 'packages/julia/test/runtests.jl'],
]
for command in commands:
    print('Running:', ' '.join(command), flush=True)
    subprocess.run(command, cwd=root, env=env, check=True)

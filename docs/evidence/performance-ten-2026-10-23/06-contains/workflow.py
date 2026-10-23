#!/usr/bin/env python3
from pathlib import Path
import subprocess, sys

here = Path(__file__).resolve().parent
def run(command, **kwargs):
    subprocess.run(command, check=True, **kwargs)

run([sys.executable, str(here / 'micro/build_micro.py')])
run([sys.executable, str(here / 'make_candidate.py')])
run(['cargo', 'fmt', '--all'], cwd='/tmp/mintx-perf-20261023/candidate-06')
run([sys.executable, str(here / 'micro/build_micro.py')])
run([sys.executable, str(here / 'micro/run.py')])
run([sys.executable, str(here / 'verify.py')])

import subprocess
from pathlib import Path
out=Path(__file__).resolve().parent
with (out/'raw/boundary-build.log').open('w') as log:
 subprocess.run(['rustc','-O','--edition=2021',str(out/'micro.rs'),'-o','/tmp/mintx-perf-20261023/quality10-boundaries'],check=True,stdout=log,stderr=subprocess.STDOUT)
subprocess.run(['python3',str(out/'run_boundaries.py')],check=True,stdout=(out/'raw/boundaries.log').open('w'),stderr=subprocess.STDOUT)

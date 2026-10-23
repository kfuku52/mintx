#!/usr/bin/env python3
from pathlib import Path
import subprocess
out=Path(__file__).resolve().parent
for label,binary in [('path-cpu','bridge_micro_path_cpu'),('hybrid-cpu','bridge_micro_hybrid_cpu')]:
 subprocess.run(['rustc','-O','--edition=2021',str(out/(binary+'.rs')),'-o',str(out/binary)],check=True)
 subprocess.run(['python3',str(out/'run_micro.py'),'--label',label,'--binary',binary],check=True)

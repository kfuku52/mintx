#!/usr/bin/env python3
from pathlib import Path
import subprocess
out=Path(__file__).resolve().parent
subprocess.run(['rustc','-O','--edition=2021',str(out/'bridge_micro_hybrid.rs'),'-o',str(out/'bridge_micro_hybrid')],check=True)
subprocess.run(['python3',str(out/'run_micro.py'),'--label','hybrid','--binary','bridge_micro_hybrid'],check=True)

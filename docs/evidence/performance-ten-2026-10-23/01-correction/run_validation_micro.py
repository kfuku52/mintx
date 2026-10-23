#!/usr/bin/env python3
import json,subprocess,sys
from pathlib import Path
out=Path(__file__).resolve().parent
candidate=Path('/tmp/mintx-perf-20261023/candidate-01')
commands=[['cargo','fmt','--all'],['cargo','test','--locked','-p','mintx-kmer','-p','mintx-v2'],['cargo','build','--locked','--release','-p','mintx-kmer','--example','correction_bench'],['python3',str(out/'run_micro.py')]]
for i,cmd in enumerate(commands):
 print('RUN',cmd,flush=True)
 result=subprocess.run(cmd,cwd=candidate,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 (out/f'validation-command-{i}.log').write_text(result.stdout)
 print(result.stdout[-4000:],flush=True)
 if result.returncode:sys.exit(result.returncode)
(out/'correction_bench.rs').write_bytes((candidate/'crates/mintx-kmer/examples/correction_bench.rs').read_bytes())

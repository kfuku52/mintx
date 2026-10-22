#!/usr/bin/env python3
from pathlib import Path
import subprocess,json,hashlib,time
source=Path('/tmp/mintx-adoption-20261022/candidate-graph')
out=Path(__file__).resolve().parent
commands=[('fmt-check.log',['cargo','fmt','--all','--','--check']),('test-release.log',['cargo','test','--locked','--release','-p','mintx-cdbg','--all-targets']),('build-release.log',['cargo','build','--locked','--release','-p','mintx-v2','--bin','mintx-v2'])]
results=[]
for name,cmd in commands:
 start=time.perf_counter()
 with (out/name).open('w') as f:
  r=subprocess.run(cmd,cwd=source,stdout=f,stderr=subprocess.STDOUT)
 results.append({'command':cmd,'exit_code':r.returncode,'elapsed_s':time.perf_counter()-start})
 (out/'validation.json').write_text(json.dumps(results,indent=2)+'\n')
 if r.returncode:raise SystemExit(r.returncode)
binary=source/'target/release/mintx-v2'
(out/'binary.json').write_text(json.dumps({'path':str(binary),'sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'source_commit':'7ffc716554ee7d10a29309726ee948901f64b70e','scope':'graph lookup refinements only; parent runs AB'},indent=2)+'\n')
print(binary)

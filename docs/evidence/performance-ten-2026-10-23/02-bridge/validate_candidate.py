#!/usr/bin/env python3
from pathlib import Path
import json,subprocess,time
out=Path(__file__).resolve().parent;source=Path('/tmp/mintx-perf-20261023/candidate-02');rows=[]
for name,cmd in [
 ('fmt',['cargo','fmt','--all']),
 ('tests',['cargo','test','--locked','-p','mintx-evidence']),
 ('release-build',['cargo','build','--locked','--release','-p','mintx-v2','--bin','mintx-v2']),
 ('fmt-check',['cargo','fmt','--all','--','--check']),
]:
 start=time.perf_counter()
 with (out/(name+'.log')).open('w') as f:result=subprocess.run(cmd,cwd=source,stdout=f,stderr=subprocess.STDOUT)
 row={'name':name,'command':cmd,'returncode':result.returncode,'seconds':time.perf_counter()-start};rows.append(row);print(row,flush=True)
 (out/'validation.json').write_text(json.dumps(rows,indent=2)+'\n')
 if result.returncode:raise SystemExit(result.returncode)

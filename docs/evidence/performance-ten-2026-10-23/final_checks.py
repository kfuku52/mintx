#!/usr/bin/env python3
"""Run documented delivery checks plus affected optimized tests, serialized."""
import hashlib,json,os,subprocess,time
from pathlib import Path
ROOT=Path('/opt/benchmark/user/repos/mintx')
OUT=ROOT/'work/performance-ten-20261023'
PY='/opt/benchmark/user/.local/share/uv/python/cpython-3.11.17-macos-aarch64-none/bin/python3.11'
WRAPPER=OUT/'run_locked.py'
env=os.environ.copy()
env['PATH']='/tmp/mintx-adoption-20261022/tools/minimap2-v2.28:'+env['PATH']
def sources():
    files=[ROOT/'Cargo.toml',ROOT/'Cargo.lock',*sorted((ROOT/'crates').rglob('*.rs')),*sorted((ROOT/'crates').rglob('Cargo.toml'))]
    return {str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
before=sources()
(OUT/'integrated-source-sha256.json').write_text(json.dumps(before,indent=2)+'\n')
commands=[
 ('fmt',['cargo','fmt','--all','--','--check']),
 ('rust-all',['cargo','test','--locked','--workspace','--all-targets']),
 ('release-build',['cargo','build','--locked','--release','--workspace','--bins']),
 ('rust-affected-release',['cargo','test','--locked','--release','-p','mintx-kmer','-p','mintx-cdbg','-p','mintx-evidence','-p','mintx-infer','-p','mintx-v2','--all-targets']),
 ('python-compileall',[PY,'-m','compileall','-q','bench']),
 ('python-unittest',[PY,'-m','unittest','discover','-s','bench','-p','test_*.py']),
]
rows=[]
for name,command in commands:
    started=time.perf_counter()
    with (OUT/(name+'.log')).open('w') as log:
        result=subprocess.run([PY,str(WRAPPER),*command],cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
    rows.append(dict(name=name,command=command,exit_code=result.returncode,wall_s=time.perf_counter()-started,source_unchanged=sources()==before))
    (OUT/'delivery-checks.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(name,result.returncode,round(rows[-1]['wall_s'],2),flush=True)
    if result.returncode or not rows[-1]['source_unchanged']:raise SystemExit(result.returncode or 1)

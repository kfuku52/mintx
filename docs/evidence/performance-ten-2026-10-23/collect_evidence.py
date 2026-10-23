#!/usr/bin/env python3
"""Copy review evidence only; omit reads, assemblies, executables and build trees."""
import hashlib,json,shutil
from pathlib import Path
ROOT=Path('/opt/benchmark/user/repos/mintx')
SOURCE=ROOT/'work/performance-ten-20261023'
DEST=ROOT/'docs/evidence/performance-ten-2026-10-23'
keep={'.json','.py','.rs','.patch','.md','.log','.txt','.csv','.s','.asm','.toml','.lock'}
DEST.mkdir(parents=True,exist_ok=True)
rows=[]
for path in sorted(SOURCE.rglob('*')):
    if not path.is_file():continue
    relative=path.relative_to(SOURCE)
    if any(part in {'target','__pycache__','.git'} for part in relative.parts):continue
    if path.suffix not in keep and path.name!='report.tsv':continue
    if path.name in {'original-lib.rs','progress.json','reads.txt','real-reads-20000.txt'}:continue
    target=DEST/relative
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(path,target)
    rows.append(dict(path=str(relative),bytes=target.stat().st_size,sha256=hashlib.sha256(target.read_bytes()).hexdigest()))
(DEST/'collection.json').write_text(json.dumps(rows,indent=2)+'\n')
print(len(rows),'review files copied',sum(r['bytes'] for r in rows),'bytes')

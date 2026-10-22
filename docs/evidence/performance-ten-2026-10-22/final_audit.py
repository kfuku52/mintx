#!/usr/bin/env python3
import hashlib,json,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
repo=Path('/opt/benchmark/user/repos/mintx');lab=Path('/tmp/mintx-perf-20261022');cache={};file_checks=0;binary_checks=0;panel_checks=[];global_hashes={}
def sha(p):
 p=Path(p)
 if p not in cache:
  h=hashlib.sha256()
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1048576),b''):h.update(b)
  cache[p]=h.hexdigest()
 return cache[p]
for raw in sorted(root.glob('[0-9][0-9]-*/ab*/raw.json')):
 d=json.loads(raw.read_text());rows=d['rows'];ident=raw.parent.parent.name[:2];expected=8 if raw.parent.name=='ab100k' or ident=='08' else 4
 assert len(rows)==expected,(str(raw),len(rows),expected)
 initial=rows[0];semantic=lambda r:{k:v for k,v in r['report'].items() if not k.endswith('_ms')}
 assert len(semantic(initial))==177
 for path,wanted in d['inputs'].items():assert sha(path)==wanted,path
 for r in rows:
  assert r['hashes']==initial['hashes'],str(raw)
  assert semantic(r)==semantic(initial),str(raw)
  for name,wanted in r['hashes'].items():
   p=raw.parent/f"{r['name']}-{r['iteration']}"/name
   assert sha(p)==wanted,str(p);file_checks+=1
  assert sha(r['cmd'][0])==r['binary_sha256'],r['cmd'][0];binary_checks+=1
 panel='100k' if raw.parent.name=='ab100k' else '1m'
 if panel in global_hashes:assert global_hashes[panel]==initial['hashes'],str(raw)
 else:global_hashes[panel]=initial['hashes']
 panel_checks.append({'proposal':raw.parent.parent.name,'panel':raw.parent.name,'runs':len(rows),'all_hashes_and_177_nontiming_fields_equal':True})
assert len(panel_checks)==12,len(panel_checks)
patches=[]
for patch in sorted(root.glob('[0-9][0-9]-*/candidate.patch')):
 subprocess.run(['git','-C',str(lab/'baseline'),'apply','--check',str(patch)],check=True,capture_output=True)
 patches.append({'proposal':patch.parent.name,'sha256':sha(patch),'applies_to_baseline':True})
assert len(patches)==10
subprocess.run(['git','diff','--exit-code','--','Cargo.toml','Cargo.lock','src','crates'],cwd=repo,check=True,capture_output=True)
for p in root.rglob('*.py'):
 if len(p.relative_to(root).parts)<=2:compile(p.read_text(),str(p),'exec')
result={'panels':panel_checks,'output_files_rehashed':file_checks,'binary_comparisons':binary_checks,'unique_files_hashed':len(cache),'patches':patches,'all_10_patches_apply':True,'product_source_unchanged':True,'python_evidence_syntax_valid':True}
(root/'final-qa.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['panels','patches']},indent=2))

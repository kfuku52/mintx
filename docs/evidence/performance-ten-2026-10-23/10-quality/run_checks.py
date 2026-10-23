from pathlib import Path
import subprocess,json
out=Path(__file__).resolve().parent
repo=Path('/tmp/mintx-perf-20261023/candidate-10')
results=[]
def run(name,cmd,cwd=repo):
 with (out/'raw'/name).open('w') as log:
  p=subprocess.run(cmd,cwd=cwd,stdout=log,stderr=subprocess.STDOUT)
 results.append({'log':name,'command':cmd,'cwd':str(cwd),'exit_code':p.returncode})
 (out/'checks.json').write_text(json.dumps(results,indent=2))
 if p.returncode:raise SystemExit(p.returncode)
run('toolchain.log',['rustc','-vV'])
run('fmt.log',['cargo','fmt','--all'])
run('fmt-check.log',['cargo','fmt','--all','--','--check'])
run('kmer-debug.log',['cargo','test','--locked','-p','mintx-kmer'])
run('kmer-release.log',['cargo','test','--locked','--release','-p','mintx-kmer'])
run('micro-alloc-build.log',['rustc','-O','--edition=2021','--cfg','alloc_counts',str(out/'micro.rs'),'-o','/tmp/mintx-perf-20261023/quality10-alloc'])
run('micro-asm-build.log',['rustc','-O','--edition=2021','--emit=asm',str(out/'micro.rs'),'-o',str(out/'raw/micro.s')])
run('micro-verify.log',['/tmp/mintx-perf-20261023/quality10-micro','verify'])
for variant in ['baseline','candidate']:
 run('ingest-'+variant+'-build.log',['cargo','build','--locked','--release','--manifest-path',str(out/'ingest'/variant/'Cargo.toml')],out)

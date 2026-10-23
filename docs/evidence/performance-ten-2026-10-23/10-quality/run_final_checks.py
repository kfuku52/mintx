from pathlib import Path
import subprocess,json
out=Path(__file__).resolve().parent
repo=Path('/tmp/mintx-perf-20261023/candidate-10'); results=[]
for name,cmd in [('final-fmt.log',['cargo','fmt','--all']),('final-fmt-check.log',['cargo','fmt','--all','--','--check']),('final-kmer-debug.log',['cargo','test','--locked','-p','mintx-kmer']),('final-kmer-release.log',['cargo','test','--locked','--release','-p','mintx-kmer']),('final-v2-release-build.log',['cargo','build','--locked','--release','-p','mintx-v2','--bin','mintx-v2'])]:
 with (out/'raw'/name).open('w') as log:p=subprocess.run(cmd,cwd=repo,stdout=log,stderr=subprocess.STDOUT)
 results.append({'log':name,'command':cmd,'cwd':str(repo),'exit_code':p.returncode});(out/'final-checks.json').write_text(json.dumps(results,indent=2))
 if p.returncode:raise SystemExit(p.returncode)

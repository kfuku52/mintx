from pathlib import Path
import subprocess,json
out=Path(__file__).resolve().parent
raw=[]
for case in ['random150','random300','random63','plateau','ascending','descending','invalid','fasta','long','k1']:
 for variant in ['baseline','candidate']:
  p=subprocess.run(['/tmp/mintx-perf-20261023/quality10-alloc',variant,case,'1'],check=True,capture_output=True,text=True)
  lines=p.stdout.splitlines();counts=dict(pair.split('=') for pair in lines[0].split())
  raw.append({'case':case,'variant':variant,**{k:int(v) for k,v in counts.items()},'result':lines[1]})
(out/'raw/allocations.json').write_text(json.dumps(raw,indent=2))

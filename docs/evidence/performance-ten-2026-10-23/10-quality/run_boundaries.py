import subprocess,time,resource,json,statistics,platform
from pathlib import Path
out=Path(__file__).resolve().parent
exe='/tmp/mintx-perf-20261023/quality10-boundaries'
cases={'k0':10000,'fallback64':10000,'fallback127':10000,'short':500000,'empty':500000}
raw=[]
for case,loops in cases.items():
 for v in ['baseline','candidate']:subprocess.run([exe,v,case,str(max(loops//8,1))],check=True,stdout=subprocess.DEVNULL)
 for pair in range(7):
  for v in (['baseline','candidate'] if pair%2==0 else ['candidate','baseline']):
   r0=resource.getrusage(resource.RUSAGE_CHILDREN); t=time.perf_counter()
   p=subprocess.run([exe,v,case,str(loops)],capture_output=True,text=True,check=True)
   r1=resource.getrusage(resource.RUSAGE_CHILDREN)
   raw.append(dict(case=case,pair=pair,variant=v,loops=loops,wall=time.perf_counter()-t,cpu=r1.ru_utime+r1.ru_stime-r0.ru_utime-r0.ru_stime,stdout=p.stdout.strip()))
 (out/'raw/boundaries.json').write_text(json.dumps(raw,indent=2))
summary={}
for case in cases:
 subset=[r for r in raw if r['case']==case]
 entry={v:{m:statistics.median(r[m] for r in subset if r['variant']==v) for m in ['wall','cpu']} for v in ['baseline','candidate']}
 entry['change_percent']={m:100*(entry['candidate'][m]/entry['baseline'][m]-1) for m in ['wall','cpu']}
 assert len({r['stdout'].split()[-1] for r in subset})==1
 summary[case]=entry
(out/'boundary-summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))

import subprocess,time,resource,json,statistics,platform
from pathlib import Path
out=Path(__file__).resolve().parent
exe='/tmp/mintx-perf-20261023/quality10-micro'
cases={'random150':10000,'random300':5000,'random63':10000,'plateau':10000,'ascending':10000,'descending':10000,'invalid':10000,'fasta':10000,'long':150,'k1':10000}
raw=[]
for case,loops in cases.items():
 for v in ['baseline','candidate']:subprocess.run([exe,v,case,str(max(loops//8,1))],check=True,stdout=subprocess.DEVNULL)
 for pair in range(7):
  for v in (['baseline','candidate'] if pair%2==0 else ['candidate','baseline']):
   r0=resource.getrusage(resource.RUSAGE_CHILDREN); t=time.perf_counter()
   p=subprocess.run([exe,v,case,str(loops)],capture_output=True,text=True,check=True)
   r1=resource.getrusage(resource.RUSAGE_CHILDREN)
   raw.append(dict(case=case,pair=pair,variant=v,loops=loops,wall=time.perf_counter()-t,cpu=r1.ru_utime+r1.ru_stime-r0.ru_utime-r0.ru_stime,stdout=p.stdout.strip()))
 (out/'raw/micro.json').write_text(json.dumps(raw,indent=2))
summary={}
for case in cases:
 subset=[r for r in raw if r['case']==case]
 entry={v:{m:statistics.median(r[m] for r in subset if r['variant']==v) for m in ['wall','cpu']} for v in ['baseline','candidate']}
 entry['change_percent']={m:100*(entry['candidate'][m]/entry['baseline'][m]-1) for m in ['wall','cpu']}
 assert len({r['stdout'].split()[-1] for r in subset})==1
 summary[case]=entry
(out/'summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))

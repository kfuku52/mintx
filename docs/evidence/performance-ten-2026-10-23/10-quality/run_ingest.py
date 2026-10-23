import subprocess,time,resource,json,statistics
from pathlib import Path
out=Path(__file__).resolve().parent
executables={v:str(out/'ingest'/v/'target/release/quality_queue_probe') for v in ['baseline','candidate']}
raw=[];summary={}
for case in ['random150','random63','plateau','invalid','fasta']:
 loops=10000
 for v in ['baseline','candidate']:
  subprocess.run([executables[v],case,'1000','/tmp/mintx-perf-20261023/quality10-ingest-'+v],check=True,stdout=subprocess.DEVNULL)
 for pair in range(7):
  for v in (['baseline','candidate'] if pair%2==0 else ['candidate','baseline']):
   r0=resource.getrusage(resource.RUSAGE_CHILDREN); t=time.perf_counter()
   p=subprocess.run([executables[v],case,str(loops),'/tmp/mintx-perf-20261023/quality10-ingest-'+v],capture_output=True,text=True,check=True)
   r1=resource.getrusage(resource.RUSAGE_CHILDREN)
   raw.append(dict(case=case,pair=pair,variant=v,loops=loops,wall=time.perf_counter()-t,cpu=r1.ru_utime+r1.ru_stime-r0.ru_utime-r0.ru_stime,**json.loads(p.stdout)))
 (out/'raw/ingest.json').write_text(json.dumps(raw,indent=2))
 subset=[r for r in raw if r['case']==case]
 assert len({(r['digest'],r['bytes']) for r in subset})==1
 e={v:{m:statistics.median(r[m] for r in subset if r['variant']==v) for m in ['wall','cpu','inner_wall']} for v in ['baseline','candidate']}
 e['change_percent']={m:100*(e['candidate'][m]/e['baseline'][m]-1) for m in ['wall','cpu','inner_wall']}
 summary[case]=e
 (out/'ingest-summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))

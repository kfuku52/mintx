import fcntl,json,subprocess,statistics,re
from pathlib import Path
lab=Path('/tmp/mintx-perf-20261022');out=Path(__file__).resolve().parent;rows=[]
with (lab/'benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for k in [3,27,32,33,63]:
  for i in range(8):
   for name in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
    r=subprocess.run(['/usr/bin/time','-l',str(out/f'index-probe-{name}'),str(k)],capture_output=True,text=True,check=True);d=json.loads(r.stdout);d.update(name=name,iteration=i,warmup=i==0,rss_bytes=int(re.search(r'(\d+)\s+maximum resident set size',r.stderr).group(1)));rows.append(d)
 (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
 summary={}
 for k in [3,27,32,33,63]:
  summary[k]={}
  for name in ['baseline','candidate']:
   r=[x for x in rows if x['k']==k and x['name']==name and not x['warmup']];summary[k][name]={field:statistics.median(x[field] for x in r)for field in ['seconds','rss_bytes','allocs','reallocs','logical_peak_bytes','logical_live_bytes','index_bytes','unique_kmers']}
  a=summary[k]['baseline'];b=summary[k]['candidate'];summary[k]['wall_reduction_percent']=100*(1-b['seconds']/a['seconds']);summary[k]['allocation_peak_reduction_percent']=100*(1-b['logical_peak_bytes']/a['logical_peak_bytes']);summary[k]['equivalent']=all(x['index_bytes']==a['index_bytes'] and x['unique_kmers']==a['unique_kmers'] for x in rows if x['k']==k)
 (out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

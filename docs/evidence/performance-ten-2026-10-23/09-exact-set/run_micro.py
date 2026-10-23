import json,os,re,statistics,subprocess,time
from pathlib import Path
out=Path(__file__).resolve().parent/'micro';rows=[]
for workload in ['hit','miss','mixed','small','build','fallback','wide']:
 for iteration in range(8):
  for name in (['baseline','candidate'] if iteration%2==0 else ['candidate','baseline']):
   cmd=[str(out/name),workload]
   start=time.perf_counter();result=subprocess.run(['/usr/bin/time','-l',*cmd],capture_output=True,text=True,check=True);wall=time.perf_counter()-start
   timing=re.search(r'([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys',result.stderr)
   rss=int(re.search(r'(\d+)\s+maximum resident set size',result.stderr).group(1))
   checksum=int(re.search('checksum=(\\d+)',result.stdout).group(1));memory=int(re.search('memory_bytes=(\\d+)',result.stdout).group(1))
   rows.append({'workload':workload,'name':name,'iteration':iteration,'warmup':iteration==0,'wall_s':wall,'cpu_user_s':float(timing.group(2)),'cpu_sys_s':float(timing.group(3)),'cpu_s':float(timing.group(2))+float(timing.group(3)),'rss_bytes':rss,'checksum':checksum,'index_bytes':memory,'loadavg':os.getloadavg(),'stdout':result.stdout,'stderr':result.stderr,'command':cmd})
   print(workload,name,iteration,round(wall,3),flush=True)
   (out/'raw.json').write_text(json.dumps(rows,indent=2)+'\n')
summary={}
for workload in ['hit','miss','mixed','small','build','fallback','wide']:
 wr=[r for r in rows if r['workload']==workload];s={}
 for name in ['baseline','candidate']:
  nr=[r for r in wr if r['name']==name and not r['warmup']]
  s[name]={f'{key}_median':statistics.median(r[key] for r in nr) for key in ['wall_s','cpu_s','rss_bytes','index_bytes']}
  s[name]['cpu_s_range']=[min(r['cpu_s'] for r in nr),max(r['cpu_s'] for r in nr)]
  s[name]['wall_s_range']=[min(r['wall_s'] for r in nr),max(r['wall_s'] for r in nr)]
 s['cpu_reduction_percent']=100*(1-s['candidate']['cpu_s_median']/s['baseline']['cpu_s_median'])
 s['wall_reduction_percent']=100*(1-s['candidate']['wall_s_median']/s['baseline']['wall_s_median'])
 s['memory_reduction_percent']=100*(1-s['candidate']['index_bytes_median']/s['baseline']['index_bytes_median'])
 s['checksum_equal']=len(set(r['checksum'] for r in wr))==1 if workload!='build' else all(r['checksum']==r['index_bytes']*150 for r in wr)
 assert s['checksum_equal'],workload
 summary[workload]=s
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))

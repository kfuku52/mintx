#!/usr/bin/env python3
import argparse,fcntl,hashlib,json,re,statistics,subprocess,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--baseline',required=True);p.add_argument('--candidate');p.add_argument('--out',required=True);p.add_argument('--repeats',type=int,default=5);p.add_argument('--loops',type=int,default=10);a=p.parse_args()
lab=Path('/tmp/mintx-perf-20261022');out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
input=Path('/opt/benchmark/user/repos/mintx/work/real-rnaseq-drr016127-3m-20260720/data/pilot100k/reads_1.fq.gz')
rows=[]
with (lab/'benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for i in range(a.repeats+1):
  names=['baseline','candidate'] if a.candidate else ['baseline']
  if i%2:names.reverse()
  for name in names:
   cmd=[str(Path(getattr(a,name)).resolve()),str(input),str(a.loops)]
   started=time.perf_counter();r=subprocess.run(['/usr/bin/time','-l']+cmd,text=True,capture_output=True);wall=time.perf_counter()-started
   (out/f'{name}-{i}.stderr').write_text(r.stderr)
   if r.returncode:raise RuntimeError(r.stderr)
   m=re.search(r'(\d+)\s+maximum resident set size',r.stderr)
   row={'name':name,'iteration':i,'warmup':i==0,'wall_s':wall,'rss_bytes':int(m.group(1)) if m else None,'output':r.stdout.strip(),'cmd':cmd};rows.append(row)
   (out/'raw.json').write_text(json.dumps({'input':str(input),'input_sha256':hashlib.sha256(input.read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n');print(name,i,wall,row['output'],flush=True)
s={}
for name in ['baseline','candidate'] if a.candidate else ['baseline']:
 r=[x for x in rows if x['name']==name and not x['warmup']];s[name]={'wall_median_s':statistics.median(x['wall_s'] for x in r),'wall_min_s':min(x['wall_s'] for x in r),'wall_max_s':max(x['wall_s'] for x in r),'rss_median_bytes':statistics.median(x['rss_bytes'] for x in r)}
s['all_outputs_equal']=len({x['output'] for x in rows})==1
if a.candidate:s['wall_reduction_percent']=100*(1-s['candidate']['wall_median_s']/s['baseline']['wall_median_s'])
(out/'summary.json').write_text(json.dumps(s,indent=2)+'\n');print(json.dumps(s,indent=2))

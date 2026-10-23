#!/usr/bin/env python3
import hashlib,json,os,platform,re,statistics,subprocess
from pathlib import Path
out=Path(__file__).resolve().parent
runner=out.parent/'run_locked.py'
probe=Path('/tmp/mintx-perf-20261023/candidate-08/target/release/placement_perf08')
rows=[]
for iteration in range(6):
 for mode in (['baseline','candidate'] if iteration%2==0 else ['candidate','baseline']):
  cmd=['python3',str(runner),'/usr/bin/time','-l',str(probe),mode,'all','1']
  p=subprocess.run(cmd,capture_output=True,text=True,check=True)
  rss=re.search(r'(\d+)\s+maximum resident set size',p.stderr)
  for line in p.stdout.splitlines():
   row=json.loads(line)
   row.update(iteration=iteration,warmup=iteration==0,rss_bytes=int(rss.group(1)) if rss else None,loadavg=os.getloadavg(),command=cmd,time_stderr=p.stderr)
   rows.append(row)
  (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
  print(iteration,mode,[(x['case'],round(x['cpu_s'],4)) for x in rows if x['iteration']==iteration and x['mode']==mode],flush=True)
summary=[]
for name in dict.fromkeys(r['case'] for r in rows):
 rr=[r for r in rows if r['case']==name and not r['warmup']]
 assert len({r['checksum'] for r in rr})==1,name
 d={'case':name,'runs_per_mode':5,'checksum':rr[0]['checksum'],'calls_per_run':rr[0]['calls'],'hit_range':[rr[0]['min_hits'],rr[0]['max_hits']],'mean_hits':rr[0]['mean_hits']}
 for metric in ['cpu_s','wall_s','allocations','reallocations','allocation_requested_bytes','rss_bytes']:
  vals={mode:[r[metric] for r in rr if r['mode']==mode] for mode in ['baseline','candidate']}
  a,b=(statistics.median(vals[mode]) for mode in ['baseline','candidate'])
  d[metric]={'baseline_median':a,'candidate_median':b,'change_pct':(b/a-1)*100 if a else None,'baseline_range':[min(vals['baseline']),max(vals['baseline'])],'candidate_range':[min(vals['candidate']),max(vals['candidate'])]}
 d['paired_cpu_reduction_pct']=[100*(1-next(r['cpu_s'] for r in rr if r['iteration']==i and r['mode']=='candidate')/next(r['cpu_s'] for r in rr if r['iteration']==i and r['mode']=='baseline')) for i in range(1,6)]
 d['inline_bytes']=rr[0]['inline_bytes']; d['old_vector_bytes']=rr[0]['old_vector_bytes']; d['allocation_probe_calls']=rr[0]['allocation_probe_calls']
 summary.append(d)
(out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
(out/'environment.json').write_text(json.dumps({'platform':platform.platform(),'machine':platform.machine(),'probe_sha256':hashlib.sha256(probe.read_bytes()).hexdigest(),'source_sha256':hashlib.sha256((out/'micro-source.rs').read_bytes()).hexdigest(),'baseline_commit':'beee8d98e0fc83807243b20e7345155dbfc2ebc1','clock':'C clock() CPU, Instant wall; benchmark-only global allocator counts outside timed region; /usr/bin/time -l RSS for all 8 cases (not attributable to individual case)','order':'1 warmup per mode then 5 alternating A/B pairs, shared global build/benchmark lock per process'},indent=2)+'\n')
print(json.dumps(summary,indent=2))

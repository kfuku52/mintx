#!/usr/bin/env python3
import fcntl,json,statistics,subprocess
from pathlib import Path
out=Path(__file__).resolve().parent
rows=[]
with Path('/tmp/mintx-perf-20261022/benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for case,n,c,it in [('panel_like',11102,14893,50),('larger',66674,80000,50),('no_classes_early_break',11102,0,50),('zero_iterations',11102,14893,0)]:
  for i in range(8):
   for mode in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
    cmd=[str(out/'em_micro'),mode,str(n),str(c),str(it),'5']
    r=json.loads(subprocess.check_output(cmd,text=True));r.update(case=case,iteration=i,warmup=i==0,command=cmd);rows.append(r)
    (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
 summary={}
 for case in sorted(set(x['case'] for x in rows)):
  vals={mode:[x for x in rows if x['case']==case and x['mode']==mode and not x['warmup']] for mode in ['baseline','candidate']}
  s={mode:{'seconds_median':statistics.median(x['seconds'] for x in v),'seconds_min':min(x['seconds'] for x in v),'seconds_max':max(x['seconds'] for x in v),'allocations_per_call':v[0]['allocations_per_call']} for mode,v in vals.items()}
  s['reduction_percent']=100*(1-s['candidate']['seconds_median']/s['baseline']['seconds_median']);summary[case]=s
 (out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 print(json.dumps(summary,indent=2))

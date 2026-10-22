#!/usr/bin/env python3
import json,re,statistics,subprocess
from pathlib import Path
out=Path(__file__).resolve().parent
subprocess.run(['rustc','--edition=2021','-O',str(out/'sort_bench.rs'),'-o',str(out/'sort_bench')],check=True)
rows=[]
for kind in ['uniform','duplicate','sorted','reverse']:
 for n in [16384,262144,1000000]:
  for rep in range(6):
   for mode in (['std','radix'] if rep%2==0 else ['radix','std']):
    p=subprocess.run(['/usr/bin/time','-l',str(out/'sort_bench'),mode,kind,str(n)],text=True,capture_output=True,check=True)
    r=json.loads(p.stdout);r.update(repeat=rep,warmup=rep==0,rss_bytes=int(re.search(r'(\d+)\s+maximum resident set size',p.stderr).group(1)));rows.append(r)
    (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
summary=[]
for kind in ['uniform','duplicate','sorted','reverse']:
 for n in [16384,262144,1000000]:
  rr=[r for r in rows if r['kind']==kind and r['n']==n and not r['warmup']];s={'kind':kind,'n':n,'hashes_identical':len(set(r['checksum'] for r in rr))==1}
  for mode in ['std','radix']:
   t=[r for r in rr if r['mode']==mode];s[mode]={'median_ns':statistics.median(r['sort_ns'] for r in t),'min_ns':min(r['sort_ns'] for r in t),'max_ns':max(r['sort_ns'] for r in t),'rss_bytes':statistics.median(r['rss_bytes'] for r in t)}
  s['reduction_percent']=100*(1-s['radix']['median_ns']/s['std']['median_ns']);summary.append(s)
(out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

#!/usr/bin/env python3
import json,statistics
from pathlib import Path
out=Path(__file__).resolve().parent
rows=json.loads((out/'micro-raw.json').read_text())
summary=[]
for name in dict.fromkeys(r['case'] for r in rows):
 rr=[r for r in rows if r['case']==name and not r['warmup']]
 by_mode={m:[r for r in rr if r['mode']==m] for m in ['baseline','candidate']}
 assert all(len(v)==7 for v in by_mode.values()),(name,{k:len(v) for k,v in by_mode.items()})
 eq_fields=['checksum','keys','ends']
 assert all(len({r[f] for r in rr})==1 for f in eq_fields)
 d={'case':name,'k':rr[0]['k'],'n':rr[0]['n'],'kind':rr[0]['kind'],'runs_per_mode':7,'equivalent_fields':eq_fields}
 for metric in ['build_cpu_s','build_wall_s','lookup_cpu_s','lookup_wall_s','key_bytes','capacity_bytes','construction_peak_bytes','rss_bytes']:
  vals={m:[r[metric] for r in by_mode[m]] for m in by_mode}
  a,b=[statistics.median(vals[m]) for m in ['baseline','candidate']]
  pairs={i:{r['mode']:r[metric] for r in rr if r['iteration']==i} for i in range(1,8)}
  changes=[(p['candidate']/p['baseline']-1)*100 for p in pairs.values()]
  d[metric]={'baseline_median':a,'candidate_median':b,'change_pct':(b/a-1)*100,'baseline_min':min(vals['baseline']),'baseline_max':max(vals['baseline']),'candidate_min':min(vals['candidate']),'candidate_max':max(vals['candidate']),'paired_change_median_pct':statistics.median(changes),'paired_change_min_pct':min(changes),'paired_change_max_pct':max(changes),'candidate_lower_pairs':sum(v<0 for v in changes)}
 summary.append(d)
(out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
for r in summary:
 print(r['case'], 'build CPU',round(r['build_cpu_s']['change_pct'],2),'lookup CPU',round(r['lookup_cpu_s']['change_pct'],2),'lookup paired',round(r['lookup_cpu_s']['paired_change_median_pct'],2),'wins',r['lookup_cpu_s']['candidate_lower_pairs'],'heap',round(r['capacity_bytes']['change_pct'],2),'peak',round(r['construction_peak_bytes']['change_pct'],2))

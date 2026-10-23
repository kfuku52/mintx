#!/usr/bin/env python3
import hashlib,json,platform,re,statistics,subprocess,time
from pathlib import Path
out=Path(__file__).resolve().parent
runner=out.parent/'run_locked.py'
probe=Path('/tmp/mintx-perf-20261023/terminal07-micro')
cases=[('narrow27',27,200000,'unique'),('narrow32',32,200000,'unique'),('wide33',33,200000,'unique'),('wide63',63,200000,'unique'),('duplicate27',27,200000,'duplicates'),('selected27',27,200000,'selected'),('small27',27,20000,'unique')]
rows=[]
for name,k,n,kind in cases:
 for iteration in range(8):
  order=['baseline','candidate'] if iteration%2==0 else ['candidate','baseline']
  for mode in order:
   cmd=['python3',str(runner),'/usr/bin/time','-l',str(probe),mode,str(k),str(n),kind]
   p=subprocess.run(cmd,capture_output=True,text=True,check=True)
   row=json.loads(p.stdout)
   rss=re.search(r'(\d+)\s+maximum resident set size',p.stderr)
   row.update(case=name,k=k,n=n,kind=kind,iteration=iteration,warmup=iteration==0,mode=mode,rss_bytes=int(rss.group(1)) if rss else None,command=cmd,time_stderr=p.stderr)
   rows.append(row)
   (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
  print(name,iteration,flush=True)
summary=[]
for name,k,n,kind in cases:
 rr=[r for r in rows if r['case']==name and not r['warmup']]
 eq_fields=['checksum','keys','ends']
 assert all(len({r[f] for r in rr})==1 for f in eq_fields),name
 d={'case':name,'k':k,'n':n,'kind':kind,'runs_per_mode':7,'equivalent_fields':eq_fields}
 for metric in ['build_cpu_s','build_wall_s','lookup_cpu_s','lookup_wall_s','key_bytes','capacity_bytes','construction_peak_bytes','rss_bytes']:
  vals={mode:[r[metric] for r in rr if r['mode']==mode] for mode in ['baseline','candidate']}
  a,b=(statistics.median(vals[mode]) for mode in ['baseline','candidate'])
  d[metric]={'baseline_median':a,'candidate_median':b,'change_pct':(b/a-1)*100,'baseline_min':min(vals['baseline']),'baseline_max':max(vals['baseline']),'candidate_min':min(vals['candidate']),'candidate_max':max(vals['candidate'])}
 summary.append(d)
(out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
(out/'environment.json').write_text(json.dumps({'platform':platform.platform(),'machine':platform.machine(),'python':platform.python_version(),'probe_sha256':hashlib.sha256(probe.read_bytes()).hexdigest(),'source_sha256':hashlib.sha256((out/'terminal_micro.rs').read_bytes()).hexdigest(),'baseline_commit':'beee8d98e0fc83807243b20e7345155dbfc2ebc1','clock':'C clock() CPU time; Instant wall; global allocator logical live/peak; /usr/bin/time -l RSS','run_order':'per case: 1 warmup per mode, then alternating 7 A/B pairs; shared lock per process'},indent=2)+'\n')
print(json.dumps(summary,indent=2))

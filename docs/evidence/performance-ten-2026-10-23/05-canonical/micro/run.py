import json, subprocess, statistics, re, os, time, hashlib
from pathlib import Path
p=Path(__file__).resolve().parent
rows=[]
(p/'raw').mkdir(exist_ok=True)
binary_hashes={n:hashlib.sha256((p/n).read_bytes()).hexdigest() for n in ['baseline','candidate']}
for mode,n in [('short',8000000),('mixed',2000000),('palindrome',1000000),('overcap',2000000),('classes-repeated',1000000),('classes-unique',150000)]:
 for i in range(6):
  for name in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
   cmd=['/usr/bin/time','-l',str(p/name),mode,str(n)]
   start=time.perf_counter();r=subprocess.run(cmd,text=True,capture_output=True,check=True);wall=time.perf_counter()-start
   result=json.loads(r.stdout)
   (p/'raw'/f'{mode}-{name}-{i}.stdout.json').write_text(r.stdout)
   (p/'raw'/f'{mode}-{name}-{i}.time.txt').write_text(r.stderr)
   timing=re.search(r'([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys',r.stderr)
   rss=re.search(r'(\d+)\s+maximum resident set size',r.stderr)
   rows.append(dict(name=name,iteration=i,warmup=i==0,wall_s=wall,cpu_s=float(timing[2])+float(timing[3]),rss_bytes=int(rss[1]),loadavg=os.getloadavg(),cmd=cmd,binary_sha256=binary_hashes[name],**result))
   (p/'raw.json').write_text(json.dumps(rows,indent=2)+'\n')
   print(mode,i,name,result['elapsed_s'],flush=True)
summary={}
for mode in ['short','mixed','palindrome','overcap','classes-repeated','classes-unique']:
 summary[mode]={}
 for name in ['baseline','candidate']:
  r=[x for x in rows if x['mode']==mode and x['name']==name and not x['warmup']]
  summary[mode][name]={k:statistics.median(x[k] for x in r) for k in ['elapsed_s','wall_s','cpu_s','rss_bytes']}
  summary[mode][name]['elapsed_min_s']=min(x['elapsed_s'] for x in r)
  summary[mode][name]['elapsed_max_s']=max(x['elapsed_s'] for x in r)
  summary[mode][name]['hash']=r[0]['hash']
  summary[mode][name]['retained_capacity_elements_sum']=r[0]['retained_capacity_elements_sum']
 summary[mode]['elapsed_reduction_percent']=100*(1-summary[mode]['candidate']['elapsed_s']/summary[mode]['baseline']['elapsed_s'])
 summary[mode]['cpu_reduction_percent']=100*(1-summary[mode]['candidate']['cpu_s']/summary[mode]['baseline']['cpu_s'])
 summary[mode]['paired_cpu_reduction_percent']=[100*(1-next(x['cpu_s'] for x in rows if x['mode']==mode and x['name']=='candidate' and x['iteration']==i)/next(x['cpu_s'] for x in rows if x['mode']==mode and x['name']=='baseline' and x['iteration']==i)) for i in range(1,6)]
 summary[mode]['hashes_identical']=len(set(x['hash'] for x in rows if x['mode']==mode))==1
 assert summary[mode]['hashes_identical']
alloc=[]
for mode in ['short','mixed','palindrome','overcap','classes-repeated','classes-unique']:
 for name in ['baseline','candidate']:
  r=subprocess.run([str(p/(name+'-alloc')),mode,'100000'],text=True,capture_output=True,check=True)
  alloc.append(dict(name=name,mode=mode,results=[json.loads(l) for l in r.stdout.splitlines()]))
(p/'allocation.json').write_text(json.dumps(alloc,indent=2)+'\n')
(p/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))

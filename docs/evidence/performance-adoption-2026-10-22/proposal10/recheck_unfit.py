import fcntl,hashlib,json,re,resource,shutil,statistics,subprocess,time
from pathlib import Path
out=Path(__file__).resolve().parent;probe=Path('/tmp/mintx-adoption-20261022/candidate-10/target/release/examples/perf_single_chunk');rows=[]
with Path('/tmp/mintx-perf-20261022/benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for case,keep,min_count in [('unique-unfit-after',False,1),('unique-chunk-exact',False,1),('mixed-keep',True,3)]:
  path=out/'micro-fixtures'/f'{case}.obs';expected=None
  for i in range(8):
   for mode in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
    run=out/'recheck-runs'/f'{case}-{mode}-{i}';run.mkdir(parents=True,exist_ok=True)
    before=resource.getrusage(resource.RUSAGE_CHILDREN);started=time.perf_counter()
    p=subprocess.run(['/usr/bin/time','-l',str(probe),mode,str(path),'1000000',str(keep).lower(),str(run),str(min_count)],capture_output=True,text=True,check=True)
    wall=time.perf_counter()-started;after=resource.getrusage(resource.RUSAGE_CHILDREN);d=json.loads(p.stdout)
    fingerprint=[d[k] for k in ['entries','signature','total_count','total_quality','total_anchor']]
    if expected is None:expected=fingerprint
    assert expected==fingerprint
    d.update(case=case,mode=mode,iteration=i,warmup=i==0,cpu_s=(after.ru_utime-before.ru_utime)+(after.ru_stime-before.ru_stime),wall_s=wall,rss_bytes=int(re.search(r'(\d+)\s+maximum resident set size',p.stderr).group(1)))
    rows.append(d);shutil.rmtree(run)
  print(case,'done',flush=True)
summary={}
for case in sorted(set(r['case'] for r in rows)):
 entry={}
 for mode in ['baseline','candidate']:
  rr=[r for r in rows if r['case']==case and r['mode']==mode and not r['warmup']]
  entry[mode]={k:{'median':statistics.median(r[k] for r in rr),'min':min(r[k] for r in rr),'max':max(r[k] for r in rr)} for k in ['finish_s','cpu_s','rss_bytes']}
 entry['finish_reduction_percent']=100*(1-entry['candidate']['finish_s']['median']/entry['baseline']['finish_s']['median']);entry['cpu_reduction_percent']=100*(1-entry['candidate']['cpu_s']['median']/entry['baseline']['cpu_s']['median'])
 entry['pairs']=[{'iteration':i,**{k:100*(1-next(r[k] for r in rows if r['case']==case and r['mode']=='candidate' and r['iteration']==i)/next(r[k] for r in rows if r['case']==case and r['mode']=='baseline' and r['iteration']==i)) for k in ['finish_s','cpu_s']}} for i in range(1,8)];summary[case]=entry
(out/'micro-recheck-raw.json').write_text(json.dumps({'probe_sha256':hashlib.sha256(probe.read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n');(out/'micro-recheck-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

import fcntl,subprocess,json,statistics,os
from pathlib import Path
out=Path(__file__).resolve().parent;lab=Path('/tmp/mintx-perf-20261022')
env=os.environ.copy();env['RUSTUP_HOME']=str(lab/'tools/rustup');env['CARGO_HOME']=str(lab/'tools/cargo')
with (lab/'benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 subprocess.run([str(lab/'tools/cargo/bin/rustc'),'-O',str(out/'rolling_bench.rs'),'-o',str(out/'rolling_bench')],env=env,check=True)
 rows=[]
 for k in [23,27,32,63]:
  for dist in ['valid','mixed']:
   for i in range(8):
    for mode in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
     row=json.loads(subprocess.check_output([str(out/'rolling_bench'),mode,str(k),dist],text=True));row.update(k=k,dist=dist,iteration=i,mode=mode,warmup=i==0);rows.append(row)
   rr=[r for r in rows if r['k']==k and r['dist']==dist]
   assert len(set((r['checksum'],r['windows']) for r in rr))==1
   (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
 summaries=[]
 for k in [23,27,32,63]:
  for dist in ['valid','mixed']:
   d={'k':k,'dist':dist}
   for mode in ['baseline','candidate']:
    rr=[r['seconds'] for r in rows if r['k']==k and r['dist']==dist and r['mode']==mode and not r['warmup']]
    d[mode]={'median_s':statistics.median(rr),'min_s':min(rr),'max_s':max(rr)}
   d['reduction_percent']=100*(1-d['candidate']['median_s']/d['baseline']['median_s']);summaries.append(d)
 (out/'micro-summary.json').write_text(json.dumps(summaries,indent=2)+'\n');print(json.dumps(summaries,indent=2))

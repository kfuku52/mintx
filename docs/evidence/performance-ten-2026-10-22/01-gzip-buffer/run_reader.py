#!/usr/bin/env python3
import os,fcntl,subprocess,time,json,re,gzip,statistics
from pathlib import Path
lab=Path('/tmp/mintx-perf-20261022'); out=Path(__file__).resolve().parent
root=Path('/opt/benchmark/user/repos/mintx'); inputs=root/'work/real-rnaseq-drr016127-3m-20260720/data/pilot100k'
env=os.environ.copy();env.update(CARGO_HOME=str(lab/'tools/cargo'),RUSTUP_HOME=str(lab/'tools/rustup'),PATH=str(lab/'tools/cargo/bin')+':'+env['PATH'],CARGO_BUILD_JOBS='4')
rows=[];compat=[]
with open(lab/'benchmark.lock','w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for name in ['baseline','candidate']:
  with open(out/f'build-{name}-reader-locked.log','w') as log:
   subprocess.run(['cargo','build','--release','--offline','--manifest-path',str(lab/f'reader01-{name}/Cargo.toml')],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 for mode in ['gzip','plain']:
  reads=[str(inputs/f'reads_{i}.fq.gz') if mode=='gzip' else str(out/f'reads_{i}.fq') for i in [1,2]]
  for run in range(8):
   for name in (['baseline','candidate'] if run%2==0 else ['candidate','baseline']):
    binary=lab/f'reader01-{name}/target/release/reader01-{name}'
    cmd=[str(binary),'3',*reads]
    start=time.perf_counter();r=subprocess.run(['/usr/bin/time','-l',*cmd],capture_output=True,text=True,check=True); elapsed=time.perf_counter()-start
    rss=int(re.search(r'(\d+)\s+maximum resident set size',r.stderr).group(1))
    rows.append({'mode':mode,'name':name,'run':run,'warmup':run==0,'wall_s':elapsed,'rss_bytes':rss,'stdout':r.stdout,'stderr':r.stderr,'cmd':cmd})
    print(mode,name,run,round(elapsed,6),rss,r.stdout.strip(),flush=True)
    (out/'reader-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
 data1=b'@r1/1\r\nacgTU\r\n+\r\nIIIII\r\n';data2=b'@r2/1\nNNGTC\n+\n12345\n'
 fixtures={'multi.fq.gz':gzip.compress(data1)+gzip.compress(data2),'truncated.fq.gz':gzip.compress(data1)[:-5],'bad-crc.fq.gz':gzip.compress(data1)[:-8]+b'\0'*8,'single.fq.gz':gzip.compress(data1),'plain.fa':b'>x\nacg\ntu\n'}
 for label,data in fixtures.items():
  path=out/label;path.write_bytes(data);result=[]
  for name in ['baseline','candidate']:
   r=subprocess.run([str(lab/f'reader01-{name}/target/release/reader01-{name}'),'1',str(path)],capture_output=True,text=True)
   result.append({'name':name,'exit':r.returncode,'stdout':r.stdout,'stderr':r.stderr})
  compat.append({'fixture':label,'results':result,'identical':all((r['exit'],r['stdout'],r['stderr'])==(result[0]['exit'],result[0]['stdout'],result[0]['stderr']) for r in result)})
summary={}
for mode in ['gzip','plain']:
 m={}
 for name in ['baseline','candidate']:
  rr=[r for r in rows if r['mode']==mode and r['name']==name and not r['warmup']]
  m[name]={'wall_median_s':statistics.median(r['wall_s'] for r in rr),'wall_min_s':min(r['wall_s'] for r in rr),'wall_max_s':max(r['wall_s'] for r in rr),'rss_median_bytes':statistics.median(r['rss_bytes'] for r in rr)}
 m['wall_reduction_pct']=100*(1-m['candidate']['wall_median_s']/m['baseline']['wall_median_s']);m['output_equivalent']=len({r['stdout'] for r in rows if r['mode']==mode})==1;summary[mode]=m
summary['fixtures']=compat
(out/'reader-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

#!/usr/bin/env python3
import fcntl,hashlib,json,os,re,statistics,struct,subprocess,time
from pathlib import Path
out=Path(__file__).resolve().parent
lab=Path('/tmp/mintx-perf-20261022')
probe=lab/'candidate-10/target/release/examples/perf_single_chunk'
rows=[];inputs={};fixtures=out/'micro-fixtures';fixtures.mkdir(exist_ok=True)
with (lab/'benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 env=os.environ.copy();env.update(CARGO_HOME=str(lab/'tools/cargo'),RUSTUP_HOME=str(lab/'tools/rustup'),CARGO_BUILD_JOBS='4');env['PATH']=str(lab/'tools/cargo/bin')+':'+env['PATH']
 with (out/'micro-build.log').open('w') as log:
  subprocess.run(['cargo','build','--locked','--release','-p','mintx-kmer','--example','perf_single_chunk','--manifest-path',str(lab/'candidate-10/Cargo.toml')],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
 cases=[]
 for name,n,cap,keep in [('below-1024',1023,1024,False),('at-1024',1024,1024,False),('above-1024',1025,1024,False),('at-million',1000000,1000000,False),('above-million',1000001,1000000,False),('keep-million',1000000,1000000,True)]:
  path=fixtures/f'{name}.obs'
  if not path.exists():
   state=0x72616e646f6d0001;data=bytearray()
   for i in range(n):
    state^=(state<<13)&0xffffffffffffffff;state^=state>>7;state^=(state<<17)&0xffffffffffffffff;state&=0xffffffffffffffff
    # 64k keys, frequent duplicates, mixed base-quality and anchor evidence.
    key=(state>>16)&0xffff
    evidence=(state%61)|(0x80 if i%3==0 else 0)
    data.extend(struct.pack('<Q',(key<<8)|evidence))
   path.write_bytes(data)
  cases.append((name,path,n,cap,keep))
 real_sources=[out.parent/'04-radix-sort/real-buckets'/f'bucket-{i:05}.obs' for i in [0,1,7,31]]
 if not all(source.is_file() for source in real_sources):
  raise RuntimeError('Missing real bucket fixtures: regenerate with ../04-radix-sort/collect_real.py; see reproduce.md')
 for source in real_sources:
  cases.append((f'real-{source.stem}',source,source.stat().st_size//8,1000000,False))
 for name,path,n,cap,keep in cases:
  inputs[name]={'path':str(path),'observations':n,'cap':cap,'keep_temps':keep,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
  expected=None
  for iteration in range(6):
   for mode in (['baseline','candidate'] if iteration%2==0 else ['candidate','baseline']):
    run=out/'micro-runs'/f'{name}-{mode}-{iteration}';run.mkdir(parents=True,exist_ok=True)
    started=time.perf_counter()
    proc=subprocess.run(['/usr/bin/time','-l',str(probe),mode,str(path),str(cap),str(keep).lower(),str(run)],capture_output=True,text=True)
    wall=time.perf_counter()-started
    if proc.returncode:raise RuntimeError(proc.stderr)
    d=json.loads(proc.stdout);match=re.search(r'(\d+)\s+maximum resident set size',proc.stderr)
    row=dict(case=name,mode=mode,iteration=iteration,warmup=iteration==0,wall_s=wall,rss_bytes=int(match.group(1)),**d)
    fingerprint=tuple(d[k] for k in ['entries','signature','total_count','total_quality','total_anchor'])
    if expected is None:expected=fingerprint
    assert fingerprint==expected,(name,mode,iteration)
    rows.append(row)
    (out/'micro-raw.json').write_text(json.dumps({'inputs':inputs,'rows':rows},indent=2)+'\n')
    # Retain JSON evidence, not duplicate temporary observation/chunk files.
    import shutil;shutil.rmtree(run)
  print(name,'complete',flush=True)
summary={}
for name in inputs:
 d={}
 for mode in ['baseline','candidate']:
  rr=[r for r in rows if r['case']==name and r['mode']==mode and not r['warmup']]
  d[mode]={'finish_median_s':statistics.median(r['finish_s'] for r in rr),'finish_min_s':min(r['finish_s'] for r in rr),'finish_max_s':max(r['finish_s'] for r in rr),'rss_median_bytes':statistics.median(r['rss_bytes'] for r in rr),'entries':rr[0]['entries'],'aggregate_files':rr[0]['aggregate_files'],'aggregate_bytes':rr[0]['aggregate_bytes']}
 d['finish_reduction_percent']=100*(1-d['candidate']['finish_median_s']/d['baseline']['finish_median_s']);d['fingerprints_equal']=True;summary[name]=d
(out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

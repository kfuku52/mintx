#!/usr/bin/env python3
import hashlib,json,os,re,shutil,statistics,subprocess,time
from pathlib import Path
out=Path(__file__).resolve().parent
binary=out/'writer_bench'
subprocess.run(['rustc','-O',str(out/'writer_bench.rs'),'-o',str(binary)],check=True)
rows=[]
for width in (8,17):
 for rep in range(4):
  capacities=[8192,65536,262144] if rep%2==0 else [262144,65536,8192]
  for capacity in capacities:
   tmp=out/'writer-files';tmp.mkdir(exist_ok=True)
   result=subprocess.run(['/usr/bin/time','-l',str(binary),str(capacity),'5000000',str(width),str(tmp)],capture_output=True,text=True,check=True)
   row=json.loads(result.stdout);row.update(repeat=rep,warmup=rep==0)
   m=re.search(r'(\d+)\s+maximum resident set size',result.stderr);row['rss_bytes']=int(m.group(1))
   digest=hashlib.sha256()
   for f in sorted(tmp.iterdir()):
    with f.open('rb') as handle:
     for block in iter(lambda:handle.read(1048576),b''):digest.update(block)
   row['output_sha256']=digest.hexdigest(); rows.append(row)
   shutil.rmtree(tmp)
   (out/'micro-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
   print(json.dumps(row),flush=True)
summary={}
for width in (8,17):
 summary[width]={}
 for capacity in (8192,65536,262144):
  r=[x for x in rows if x['width']==width and x['capacity']==capacity and not x['warmup']]
  summary[width][capacity]={'wall_median_s':statistics.median(x['wall_seconds'] for x in r),'rss_median_bytes':statistics.median(x['rss_bytes'] for x in r),'write_calls':statistics.median(x['underlying_write_calls'] for x in r),'hash':r[0]['output_sha256']}
 summary[width]['hashes_identical']=len(set(x['output_sha256'] for x in rows if x['width']==width))==1
(out/'micro-summary.json').write_text(json.dumps(summary,indent=2)+'\n')

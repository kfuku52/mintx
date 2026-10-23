#!/usr/bin/env python3
import argparse,fcntl,hashlib,json,os,re,subprocess,time,statistics
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--baseline',required=True);p.add_argument('--candidate',required=True);p.add_argument('--out',required=True);p.add_argument('--pairs',choices=['100k','1m'],default='100k');p.add_argument('--threads',type=int,default=8);p.add_argument('--repeats',type=int,default=3);p.add_argument('--lock-per-pair',action='store_true');p.add_argument('--extra-arg',action='append',default=[]);p.add_argument('--allow-report-field',action='append',default=[]);a=p.parse_args()
lab=Path('/tmp/mintx-perf-20261023');out=Path(a.out).resolve();out.mkdir(parents=True,exist_ok=True);root=Path('/opt/benchmark/user/repos/mintx')
if a.pairs=='100k': stem=root/'work/real-rnaseq-drr016127-3m-20260720/data/pilot100k';inputs=[stem/'reads_1.fq.gz',stem/'reads_2.fq.gz']
else: stem=root/'work/real-rnaseq-drr016127-1m-20260720/data';inputs=[stem/f'DRR016127.seed20260720.n1m_{i}.fq.gz' for i in (1,2)]
def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
 return h.hexdigest()
rows=[]
with (lab/'benchmark.lock').open('w') as lock:
 if not a.lock_per_pair: fcntl.flock(lock,fcntl.LOCK_EX)
 for i in range(a.repeats+1):
  if a.lock_per_pair: fcntl.flock(lock,fcntl.LOCK_EX)
  for name in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
   binary=Path(getattr(a,name)).resolve();run=out/f'{name}-{i}';run.mkdir(exist_ok=True)
   cmd=[str(binary),'assemble','--engine','v2','--v2-balanced','--v2-threads',str(a.threads),'-1',str(inputs[0]),'-2',str(inputs[1]),'-o',str(run/'transcripts.fa'),'--report',str(run/'report.tsv'),'--component-confidence',str(run/'confidence.tsv'),'--v2-tier-prefix',str(run/'tier'),'--work-dir',str(run/'tmp')]
   if binary.name.startswith('mintx-v2'):
    cmd=[str(binary),'--balanced','--threads',str(a.threads),'-1',str(inputs[0]),'-2',str(inputs[1]),'-o',str(run/'transcripts.fa'),'--report',str(run/'report.tsv'),'--confidence',str(run/'confidence.tsv'),'--tier-prefix',str(run/'tier'),'--work-dir',str(run/'tmp')]
   cmd += a.extra_arg
   started=time.perf_counter()
   with (run/'stdout.txt').open('w') as stdout,(run/'stderr-time.txt').open('w') as stderr:
    result=subprocess.run(['/usr/bin/time','-l']+cmd,stdout=stdout,stderr=stderr)
   wall=time.perf_counter()-started
   if result.returncode:raise RuntimeError(f'{name} failed: {run}')
   stderr=(run/'stderr-time.txt').read_text();m=re.search(r'(\d+)\s+maximum resident set size',stderr)
   report=dict(line.rstrip('\n').split('\t',1) for line in (run/'report.tsv').read_text().splitlines() if '\t' in line)
   hashes={x.name:sha(x) for x in sorted(run.iterdir()) if x.suffix=='.fa' or x.name=='confidence.tsv'}
   cpu_match=re.search(r'([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys',stderr)
   if not cpu_match:raise RuntimeError('missing macOS CPU timing')
   row={'cpu_user_s':float(cpu_match.group(2)),'cpu_sys_s':float(cpu_match.group(3)),'cpu_s':float(cpu_match.group(2))+float(cpu_match.group(3)),'loadavg':os.getloadavg(),'name':name,'iteration':i,'warmup':i==0,'wall_s':wall,'rss_bytes':int(m.group(1)) if m else None,'hashes':hashes,'report':report,'cmd':cmd,'binary_sha256':sha(binary)};rows.append(row)
   (out/'raw.json').write_text(json.dumps({'inputs':{str(x):sha(x) for x in inputs},'rows':rows},indent=2)+'\n')
   print(name,i,round(wall,3),row['rss_bytes'],hashes['transcripts.fa'],flush=True)
  if a.lock_per_pair:
   fcntl.flock(lock,fcntl.LOCK_UN)
   time.sleep(0.05)
summary={}
for name in ['baseline','candidate']:
 rr=[x for x in rows if x['name']==name and not x['warmup']];summary[name]={'wall_median_s':statistics.median(x['wall_s'] for x in rr),'wall_min_s':min(x['wall_s'] for x in rr),'wall_max_s':max(x['wall_s'] for x in rr),'cpu_median_s':statistics.median(x['cpu_s'] for x in rr),'rss_median_bytes':statistics.median(x['rss_bytes'] for x in rr)}
nontiming=lambda r:{k:v for k,v in r.items() if not (k.endswith('_ms') or k.endswith('_ns')) and k not in a.allow_report_field}
summary['all_non_timing_reports_identical']=all(nontiming(x['report'])==nontiming(rows[0]['report']) for x in rows)
summary['lock_scope']='pair' if a.lock_per_pair else 'panel'
summary['extra_args']=a.extra_arg
summary['allowed_report_differences']=a.allow_report_field
summary['non_timing_report_fields']=len(nontiming(rows[0]['report']))
summary['paired_wall_reduction_percent']=[100*(1-next(x['wall_s'] for x in rows if x['name']=='candidate' and x['iteration']==i)/next(x['wall_s'] for x in rows if x['name']=='baseline' and x['iteration']==i)) for i in range(1,a.repeats+1)]
summary['cpu_reduction_percent']=100*(1-summary['candidate']['cpu_median_s']/summary['baseline']['cpu_median_s']);summary['wall_reduction_percent']=100*(1-summary['candidate']['wall_median_s']/summary['baseline']['wall_median_s']);summary['rss_reduction_percent']=100*(1-summary['candidate']['rss_median_bytes']/summary['baseline']['rss_median_bytes']);summary['all_output_hashes_identical']=all(x['hashes']==rows[0]['hashes'] for x in rows);(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

assert summary['all_output_hashes_identical'], 'output hash mismatch'
assert summary['all_non_timing_reports_identical'], 'non-timing report mismatch'

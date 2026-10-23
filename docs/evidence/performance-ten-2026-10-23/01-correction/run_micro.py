#!/usr/bin/env python3
import hashlib,json,os,platform,re,statistics,subprocess,time
from pathlib import Path
out=Path(__file__).resolve().parent
binary=Path('/tmp/mintx-perf-20261023/candidate-01/target/release/examples/correction_bench')
rows=[]
metadata={'platform':platform.platform(),'processor':platform.processor(),'rustc':subprocess.check_output(['rustc','-Vv'],text=True),'cargo':subprocess.check_output(['cargo','-V'],text=True),'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'candidate_source_sha256':hashlib.sha256(Path('/tmp/mintx-perf-20261023/candidate-01/crates/mintx-kmer/src/lib.rs').read_bytes()).hexdigest(),'baseline_function_sha256':hashlib.sha256((out/'baseline_fn.rs').read_bytes()).hexdigest(),'baseline_commit':'beee8d98e0fc83807243b20e7345155dbfc2ebc1','input_seed':'0x98de2301abc91234','truth_reads':256,'read_length':150,'min_gain':2,'min_solid_windows':2}
(out/'micro-summary.json').unlink(missing_ok=True)
def run(mode,k,errors,loops,iteration,warmup):
 cmd=[str(binary),mode,str(k),str(errors),str(loops)]
 result=subprocess.run(['/usr/bin/time','-l']+cmd,text=True,capture_output=True,check=True)
 row=json.loads(result.stdout);timing=re.search(r'([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys',result.stderr);rss=re.search(r'(\d+)\s+maximum resident set size',result.stderr)
 row.update(cpu_user_s=float(timing.group(2)),cpu_sys_s=float(timing.group(3)),rss_bytes=int(rss.group(1)),iteration=iteration,warmup=warmup,loadavg=os.getloadavg(),cmd=cmd)
 return row
validation=subprocess.run([str(binary),'validate'],text=True,capture_output=True)
(out/'validation.json').write_text(validation.stdout)
(out/'validation-stderr.txt').write_text(validation.stderr)
validation.check_returncode()
for k,errors in [(21,0),(21,1),(21,3),(31,1),(33,1),(63,1),(31,999)]:
 calibration=run('baseline',k,errors,5,-1,True)
 loops=min(2000,max(2,round(5*0.4e9/calibration['ns'])))
 for iteration in range(8):
  for mode in (['baseline','candidate'] if iteration%2==0 else ['candidate','baseline']):
   row=run(mode,k,errors,loops,iteration,iteration==0);rows.append(row)
   (out/'micro-raw.json').write_text(json.dumps({'environment':metadata,'rows':rows},indent=2)+'\n')
 summary={}
 for mode in ['baseline','candidate']:
  rr=[r for r in rows if r['k']==k and r['errors']==errors and r['mode']==mode and not r['warmup']]
  summary[mode]={'ns_median':statistics.median(r['ns'] for r in rr),'ns_min':min(r['ns'] for r in rr),'ns_max':max(r['ns'] for r in rr),'cpu_median_s':statistics.median(r['cpu_user_s']+r['cpu_sys_s'] for r in rr),'rss_median_bytes':statistics.median(r['rss_bytes'] for r in rr)}
 digest=[r['digest'] for r in rows if r['k']==k and r['errors']==errors]
 assert len(set(digest))==1,(k,errors,digest)
 summary.update(k=k,errors=errors,output_digest_identical=True,cpu_reduction_percent=100*(1-summary['candidate']['cpu_median_s']/summary['baseline']['cpu_median_s']),rss_reduction_percent=100*(1-summary['candidate']['rss_median_bytes']/summary['baseline']['rss_median_bytes']),wall_reduction_percent=100*(1-summary['candidate']['ns_median']/summary['baseline']['ns_median']),paired_reduction_percent=[100*(1-next(r['ns'] for r in rows if r['mode']=='candidate' and r['k']==k and r['errors']==errors and r['iteration']==i)/next(r['ns'] for r in rows if r['mode']=='baseline' and r['k']==k and r['errors']==errors and r['iteration']==i)) for i in range(1,8)])
 previous=json.loads((out/'micro-summary.json').read_text()) if (out/'micro-summary.json').exists() else []
 previous.append(summary);(out/'micro-summary.json').write_text(json.dumps(previous,indent=2)+'\n')
 print(json.dumps(summary),flush=True)

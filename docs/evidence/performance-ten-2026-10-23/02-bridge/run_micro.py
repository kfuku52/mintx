#!/usr/bin/env python3
import argparse,json,statistics,subprocess,platform,hashlib,os
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--label',default='path');p.add_argument('--binary',default='bridge_micro');a=p.parse_args();out=Path(__file__).resolve().parent
with (out/(a.label+'-raw.json')).open('w') as stdout,(out/(a.label+'-time.txt')).open('w') as stderr:
 subprocess.run(['/usr/bin/time','-l',str(out/a.binary)],stdout=stdout,stderr=stderr,check=True)
data=json.loads((out/(a.label+'-raw.json')).read_text());data['metadata']={'binary':str(out/a.binary),'binary_sha256':hashlib.sha256((out/a.binary).read_bytes()).hexdigest(),'platform':platform.platform(),'loadavg':os.getloadavg(),'compiler':['rustc','-O','--edition=2021'],'warmups':2,'repeats':7,'target_seconds_per_batch':0.005 if a.binary.endswith('_cpu') else 0.025,'clock':'process_cpu' if a.binary.endswith('_cpu') else 'wall'};(out/(a.label+'-raw.json')).write_text(json.dumps(data,indent=2)+'\n');summary=[]
for depth in sorted(set(x['depth'] for x in data['rows'])):
 for kind in dict.fromkeys(x['kind'] for x in data['rows']):
  result={'depth':depth,'kind':kind}
  for name in ['baseline','candidate']:
   values=[x['ns_per_call'] for x in data['rows'] if x['depth']==depth and x['kind']==kind and x['version']==name]
   result[name+'_median_ns']=statistics.median(values);result[name+'_min_ns']=min(values);result[name+'_max_ns']=max(values)
   wall=[x['wall_seconds']*1e9/x['iterations'] for x in data['rows'] if x['depth']==depth and x['kind']==kind and x['version']==name and 'wall_seconds' in x]
   if wall:result[name+'_wall_median_ns']=statistics.median(wall)
  result['reduction_percent']=100*(1-result['candidate_median_ns']/result['baseline_median_ns']);summary.append(result)
answer={'clock':data['metadata']['clock'],'equivalence_cases':data['equivalence_cases'],'solution_histogram':data['solution_histogram'],'environment':{'platform':platform.platform(),'rustc':subprocess.check_output(['rustc','--version'],text=True).strip()},'rows':summary}
(out/(a.label+'-summary.json')).write_text(json.dumps(answer,indent=2)+'\n');print(json.dumps(answer,indent=2))

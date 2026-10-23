import json,re,subprocess
from pathlib import Path
out=Path(__file__).resolve().parent
probe=Path('/tmp/mintx-perf-20261023/candidate-08/target/release/placement_alloc08')
rows=[]
for mode in ['baseline','candidate']:
 p=subprocess.run([str(probe),mode,'all','1'],capture_output=True,text=True,check=True)
 values=[json.loads(line) for line in p.stdout.splitlines()]
 for i in range(0,len(values),2):
  peak,measure=values[i:i+2]
  assert peak['case']==measure['case']
  peak.update(allocations=measure['allocations'],reallocations=measure['reallocations'],allocation_probe_calls=measure['allocation_probe_calls'],requested_bytes=measure['allocation_requested_bytes'])
  rows.append(peak)
(out/'allocation-raw.json').write_text(json.dumps(rows,indent=2)+'\n')
summary=[]
for name in dict.fromkeys(r['case'] for r in rows):
 a,b=[next(r for r in rows if r['mode']==mode and r['case']==name) for mode in ['baseline','candidate']]
 summary.append({'case':name,'baseline_peak_heap_bytes':a['logical_peak_heap_bytes'],'candidate_peak_heap_bytes':b['logical_peak_heap_bytes'],'heap_reduction_bytes':a['logical_peak_heap_bytes']-b['logical_peak_heap_bytes'],'baseline_allocations_per_call':a['allocations']/a['allocation_probe_calls'],'candidate_allocations_per_call':b['allocations']/b['allocation_probe_calls'],'baseline_reallocations_per_call':a['reallocations']/a['allocation_probe_calls'],'candidate_reallocations_per_call':b['reallocations']/b['allocation_probe_calls']})
(out/'allocation-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
probe=Path('/tmp/mintx-perf-20261023/placement08-micro')
s=subprocess.run(['/usr/bin/otool','-tvV',str(probe)],capture_output=True,text=True,check=True).stdout
lines=s.splitlines(); snippets=[]; frames={}
for i,line in enumerate(lines):
 if line.endswith('frozen_thread:') or line.endswith('thread_with_offsets:'):
  mode='baseline' if line.endswith('frozen_thread:') else 'candidate'
  snippets += lines[i:i+16]
  m=re.search(r'sub\s+sp, sp, #0x([0-9a-f]+)',lines[i+1]); frames[mode]=int(m.group(1),16)
(out/'stack-frame-assembly.txt').write_text('\n'.join(snippets)+'\n')
frames['candidate_minus_baseline_bytes']=frames['candidate']-frames['baseline']
(out/'stack-frame-summary.json').write_text(json.dumps(frames,indent=2)+'\n')
print(json.dumps(summary,indent=2)); print(json.dumps(frames))

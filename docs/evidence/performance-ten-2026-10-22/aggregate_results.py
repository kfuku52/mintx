#!/usr/bin/env python3
"""Recalculate pilot metrics from per-run evidence; does not run workloads."""
import hashlib,json,statistics
from pathlib import Path
root=Path(__file__).resolve().parent
names={1:'gzip-buffer',2:'gzip-backend',3:'counter-io',4:'radix-sort',5:'u64-rolling',6:'correction-scratch',7:'placement-preallocate',8:'terminal-bounds',9:'em-workspace',10:'single-chunk'}
results=[]
for number,name in names.items():
 folder=root/f'{number:02}-{name}'; item={'id':number,'directory':folder.name,'panels':{}}
 for raw in sorted(folder.glob('ab*/raw.json')):
  data=json.loads(raw.read_text());rows=data['rows']; measured=[r for r in rows if not r['warmup']]
  if not measured:continue
  variants={}
  for variant in ['baseline','candidate']:
   values=[r for r in measured if r['name']==variant]
   variants[variant]={'n':len(values),'wall_median_s':statistics.median(r['wall_s'] for r in values),'wall_range_s':[min(r['wall_s'] for r in values),max(r['wall_s'] for r in values)],'rss_median_bytes':statistics.median(r['rss_bytes'] for r in values),'binary_sha256':sorted(set(r['binary_sha256'] for r in rows if r['name']==variant))}
  pairs=[]
  for index in sorted(set(r['iteration'] for r in measured)):
   by_name={r['name']:r for r in measured if r['iteration']==index}
   if set(by_name)!={'baseline','candidate'}:continue
   a,b=by_name['baseline'],by_name['candidate'];pairs.append({'iteration':index,'wall_reduction_percent':100*(1-b['wall_s']/a['wall_s']),'rss_reduction_percent':100*(1-b['rss_bytes']/a['rss_bytes'])})
  first=rows[0];semantic=lambda r:{k:v for k,v in r['report'].items() if not k.endswith('_ms')}
  expected_runs=8 if raw.parent.name=='ab100k' or number==8 else 4
  panel={'expected_run_count':expected_runs,'complete':len(rows)==expected_runs,'variants':variants,'paired_changes':pairs,'ratio_of_wall_medians_reduction_percent':100*(1-variants['candidate']['wall_median_s']/variants['baseline']['wall_median_s']),'paired_wall_reduction_median_percent':statistics.median(x['wall_reduction_percent'] for x in pairs) if pairs else None,'all_output_hashes_identical':all(r['hashes']==first['hashes'] for r in rows),'all_non_timing_report_values_identical':all(semantic(r)==semantic(first) for r in rows),'non_timing_fields':len(semantic(first)),'inputs':data['inputs'],'run_count':len(rows)}
  for key in ['count_ms','count_initial_finish_ms','count_low_correction_finish_ms','count_primary_correction_finish_ms','graph_ms','evidence_ms','inference_ms','paired_terminal_extension_ms']:
   if key in first['report']:panel.setdefault('stage_medians_ms',{})[key]={variant:statistics.median(int(r['report'][key]) for r in measured if r['name']==variant) for variant in variants}
  item['panels'][raw.parent.name]=panel
 results.append(item)
(root/'all-proposals.json').write_text(json.dumps(results,indent=2)+'\n')
for row in results:
 for name,panel in row['panels'].items():
  a,b=(panel['variants'][n] for n in ['baseline','candidate']);print(row['id'],name,f"{a['wall_median_s']:.3f}->{b['wall_median_s']:.3f}",f"pair median {panel['paired_wall_reduction_median_percent']:+.2f}%",panel['all_output_hashes_identical'],panel['all_non_timing_report_values_identical'])

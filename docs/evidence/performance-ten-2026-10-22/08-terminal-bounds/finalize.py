from pathlib import Path
import csv,difflib,hashlib,json,re,shutil,statistics
out=Path('/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/08-terminal-bounds');lab=Path('/tmp/mintx-perf-20261022')
base=(lab/'baseline/crates/mintx-v2/src/lib.rs').read_text();candidate=(lab/'candidate-08/crates/mintx-v2/src/lib.rs').read_text()
(out/'candidate.patch').write_text(''.join(difflib.unified_diff(base.splitlines(True),candidate.splitlines(True),fromfile='a/crates/mintx-v2/src/lib.rs',tofile='b/crates/mintx-v2/src/lib.rs')))
for name in ['run_locked.py','ab_benchmark.py']:shutil.copy2(lab/name,out/name)
d=json.loads((out/'ab100k/raw.json').read_text());summary=json.loads((out/'ab100k/summary.json').read_text());rows=d['rows'];pairs=[]
for i in (1,2,3):
 a=next(r for r in rows if r['name']=='baseline' and r['iteration']==i);b=next(r for r in rows if r['name']=='candidate' and r['iteration']==i)
 pairs.append({'iteration':i,'wall_baseline_s':a['wall_s'],'wall_candidate_s':b['wall_s'],'wall_reduction_percent':100*(1-b['wall_s']/a['wall_s']),'stage_baseline_ms':int(a['report']['paired_terminal_extension_ms']),'stage_candidate_ms':int(b['report']['paired_terminal_extension_ms']),'stage_reduction_percent':100*(1-int(b['report']['paired_terminal_extension_ms'])/int(a['report']['paired_terminal_extension_ms']))})
non_timing=lambda row:{k:v for k,v in row['report'].items() if not k.endswith('_ms')}
report_equal=all(non_timing(r)==non_timing(rows[0]) for r in rows)
stages={name:statistics.median(int(r['report']['paired_terminal_extension_ms']) for r in rows if r['name']==name and not r['warmup']) for name in ['baseline','candidate']}
testlog=(out/'tests.log').read_text();tests=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed',testlog)
result={'proposal':8,'title':'Bound exact mate-marker lookup to the admissible terminal interval','decision':'conditional_candidate_pending_1m_confirmation','source_commit':'cdae89a3aa56bc2cda92ac84e33de74808d9d3a1','source_copy':str(lab/'candidate-08'),'binary':str(lab/'candidate-08/target/release/mintx-v2'),'binary_sha256':hashlib.sha256((lab/'candidate-08/target/release/mintx-v2').read_bytes()).hexdigest(),'whole_pipeline_100k':summary,'paired_reductions':pairs,'paired_wall_reduction_median_percent':statistics.median(x['wall_reduction_percent'] for x in pairs),'target_stage_medians_ms':stages,'target_stage_reduction_percent':100*(1-stages['candidate']/stages['baseline']),'non_timing_report_items':len(non_timing(rows[0])),'all_non_timing_report_values_identical':report_equal,'tests':{'passed':sum(int(x[1]) for x in tests),'failed':sum(int(x[2]) for x in tests),'suites':len(tests),'frozen_full_scan_differential_test':True},'micro':'micro-summary.json','limitations':['100k pilot only; 1m follow-up owned by parent','External unrelated CPU jobs active; global median ratio is not a statistically established universal speedup','Short or immediate-prefix-hit lookups see no benefit and a few ns overhead','No memory reduction claim; unchanged allocation behavior'],'production_code_integrated':False}
(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

#!/usr/bin/env python3
from pathlib import Path
import json, subprocess, statistics, time, platform

here = Path(__file__).resolve().parent
out = here.parent
cases = ['empty', 'oversize', 'single_reverse', 'single_miss', 'forward_early', 'forward_late', 'reverse_short', 'miss_short', 'partial_short', 'forward_long', 'reverse_long', 'miss_long', 'partial_long', 'partial_first_long', 'partial_middle_long', 'reverse_long_container', 'miss_long_container', 'reverse_huge', 'miss_huge']
cases += [f'boundary_{kind}_{length}' for length in [1, 2] for kind in ['reverse', 'miss', 'partial', 'repeat_partial']]

def run(variant, case, iterations):
    return json.loads(subprocess.check_output([str(here / variant), case, str(iterations)], text=True))

raw = []
allocations = []
variants = ['baseline', 'candidate-06']
for case in cases:
    calibration = run('baseline', case, 2000)
    iterations = max(2000, min(20_000_000, int(2000 * 0.16 / max(calibration['cpu_s'], 0.000001))))
    for variant in variants:
        warmup = run(variant, case, iterations)
        raw.append(dict(warmup, variant=variant, round=-1))
        allocations.append(dict(run(variant + '-alloc', case, 128), variant=variant))
    (out / 'raw/allocations.json').write_text(json.dumps(allocations, indent=2) + '\n')
    for round in range(7):
        order = variants if round % 2 == 0 else variants[::-1]
        for variant in order:
            data = run(variant, case, iterations)
            raw.append(dict(data, variant=variant, round=round))
            (out / 'raw/micro.json').write_text(json.dumps(raw, indent=2) + '\n')
    print(case, iterations, flush=True)

summary = {'environment': {'platform': platform.platform(), 'processor': platform.processor(), 'time': time.strftime('%Y-%m-%d %H:%M:%S %z')}, 'cases': []}
for case in cases:
    rows = [r for r in raw if r['case'] == case and r['round'] >= 0]
    b = [r for r in rows if r['variant'] == 'baseline']
    c = [r for r in rows if r['variant'] == 'candidate-06']
    assert len(b) == len(c) == 7
    assert {r['matches'] for r in rows} == {b[0]['matches']}
    results = {'case': case, 'iterations': b[0]['iterations'], 'matches': b[0]['matches']}
    for metric in ['cpu_s', 'wall_s']:
        med_b, med_c = statistics.median(r[metric] for r in b), statistics.median(r[metric] for r in c)
        ratios = [c[i][metric] / b[i][metric] for i in range(7)]
        results[metric] = {'baseline_median': med_b, 'candidate_median': med_c, 'median_ratio': med_c / med_b, 'paired_ratio_median': statistics.median(ratios), 'paired_ratio_range': [min(ratios), max(ratios)]}
    for metric in ['allocs', 'bytes']:
        counts = [a for a in allocations if a['case'] == case]
        results[metric] = {a['variant']: a[metric] / a['iterations'] for a in counts}
    summary['cases'].append(results)
(out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')

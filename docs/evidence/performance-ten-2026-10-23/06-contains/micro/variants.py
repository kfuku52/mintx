#!/usr/bin/env python3
"""Compare small safe loop forms after the same endpoint prefilter."""
from pathlib import Path
import subprocess, json, statistics

here = Path(__file__).resolve().parent
source = (here / 'endpoint-base.rs').read_text()
variants = {
    'endpoint': source,
    'eq': source.replace('actual.id == expected.id && actual.forward != expected.forward', '*actual == expected.reverse()'),
    'bitand': source.replace('actual.id == expected.id && actual.forward != expected.forward', '(actual.id == expected.id) & (actual.forward != expected.forward)'),
    'iter-eq': source.replace('''.zip(needle[1..last].iter().rev())
                .all(|(actual, expected)| {
                    actual.id == expected.id && actual.forward != expected.forward
                })''', '''.copied()
                .eq(needle[1..last].iter().rev().map(|u| u.reverse()))'''),
}
for name, body in variants.items():
    assert name == 'endpoint' or body != source, name
    path = here / (name + '.rs')
    path.write_text(body)
    subprocess.run(['rustc', '--edition=2021', '-A', 'dead_code', '-C', 'opt-level=3', '-C', 'codegen-units=1', str(path), '-o', str(here / name)], check=True)

def run(name, case, count):
    return json.loads(subprocess.check_output([str(here / name), case, str(count)], text=True))

raw = []
names = ['baseline', *variants]
for case in ['partial_middle_long', 'forward_long', 'reverse_short']:
    cal = run('baseline', case, 2000)
    count = max(2000, min(20_000_000, int(2000 * .25 / cal['cpu_s'])))
    for name in names:
        raw.append(dict(run(name, case, count), variant=name, round=-1))
    for round in range(7):
        order = names if round % 2 == 0 else names[::-1]
        for name in order:
            raw.append(dict(run(name, case, count), variant=name, round=round))
        (here.parent / 'raw/variants.json').write_text(json.dumps(raw, indent=2)+'\n')
summary = []
for case in dict.fromkeys(r['case'] for r in raw):
    base = statistics.median(r['cpu_s'] for r in raw if r['case']==case and r['variant']=='baseline' and r['round']>=0)
    for name in names:
        rows = [r for r in raw if r['case']==case and r['variant']==name and r['round']>=0]
        summary.append(dict(case=case, variant=name, cpu_s=statistics.median(r['cpu_s'] for r in rows), ratio=statistics.median(r['cpu_s'] for r in rows)/base, wall_s=statistics.median(r['wall_s'] for r in rows)))
(here.parent / 'variants-summary.json').write_text(json.dumps(summary, indent=2)+'\n')
for row in summary: print(row, flush=True)

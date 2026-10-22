#!/usr/bin/env python3
"""Rehash original local outputs and verify non-timing reports independently."""
import hashlib
import json
from pathlib import Path

root = Path('/opt/benchmark/user/repos/mintx')
work = root/'work/performance-adoption-20261022'
cache = {}
def sha(path):
    path = Path(path)
    if path not in cache:
        h = hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda: f.read(1048576), b''):
                h.update(block)
        cache[path] = h.hexdigest()
    return cache[path]
def semantic(report):
    return {k: v for k, v in report.items() if not k.endswith('_ms')}
def from_report(path):
    return dict(line.split('\t', 1) for line in Path(path).read_text().splitlines() if '\t' in line)
panels = []
output_files = 0
binary_checks = 0
for relative in ['proposal07-ab100k', 'proposal08-ab100k', 'proposal10/ab100k',
                 'graph-ab100k', 'combined-ab100k', 'combined-ab1m']:
    data = json.loads((work/relative/'raw.json').read_text())
    rows = data['rows']
    assert len(rows) == 8
    ref = semantic(rows[0]['report'])
    assert len(ref) == 177
    for path, expected in data['inputs'].items():
        assert sha(path) == expected
    for row in rows:
        assert row['hashes'] == rows[0]['hashes']
        assert semantic(row['report']) == ref
        output = Path(row['cmd'][row['cmd'].index('-o')+1]).parent
        actual_names = {f.name for f in output.iterdir() if f.is_file() and (f.suffix == '.fa' or f.name == 'confidence.tsv')}
        assert actual_names == set(row['hashes'])
        for name, expected in row['hashes'].items():
            assert sha(output/name) == expected
            output_files += 1
        assert from_report(output/'report.tsv') == row['report']
        binary = Path(row['cmd'][0])
        if relative == 'proposal10/ab100k' and row['name'] == 'candidate':
            binary = work/'proposal10/pre-lightweight-helper/target/release/mintx-v2'
        assert sha(binary) == row['binary_sha256'], (relative, row['name'], binary)
        binary_checks += 1
    pairs = []
    for i in [1, 2, 3]:
        a = next(r for r in rows if r['iteration'] == i and r['name'] == 'baseline')
        b = next(r for r in rows if r['iteration'] == i and r['name'] == 'candidate')
        pairs.append({metric: 100*(1-b[metric]/a[metric]) for metric in ['wall_s', 'cpu_s', 'rss_bytes']})
    panels.append(dict(panel=relative, runs=len(rows), identical_outputs=True,
                       identical_semantic_fields=177, paired_reductions_percent=pairs))

cli = json.loads((work/'cli-regression/results.json').read_text())
assert len(cli) == 14
spill_files = 0
for case in cli:
    for variant in case['variants']:
        output = Path(variant['cmd'][variant['cmd'].index('-o')+1]).parent
        for name, expected in variant['emitted'].items():
            assert sha(output/name) == expected
            output_files += 1
        if case['success']:
            assert semantic(from_report(output/'report.tsv')) == variant['report']
        counters = sorted((d for d in (output/'tmp').glob('count-k*') if d.is_dir()), key=lambda d: int(d.name.rsplit('-', 1)[1]))
        actual = {f'{i:02}-{d.name.split("-")[1]}/{f.relative_to(d)}': sha(f)
                  for i, d in enumerate(counters) for f in d.rglob('*') if f.is_file() and f.suffix in ['.obs', '.agg']}
        assert actual == variant['spills']
        spill_files += len(actual)
    for field in ['returncode', 'failure_stderr', 'emitted', 'report', 'spills']:
        assert case['variants'][0][field] == case['variants'][1][field]

frontend = json.loads((work/'frontend/result.json').read_text())
for name, expected in frontend['output_hashes'].items():
    assert sha(work/'frontend'/name) == expected
    output_files += 1
assert frontend['all_identical'] and frontend['version'] == 'mintx 0.3.3'
assert sha(root/'target/release/mintx') == frontend['binary_sha256']
unrelated = json.loads((work/'unrelated-sha256.json').read_text())
for path, expected in unrelated.items():
    assert sha(root/path) == expected
result = dict(panels=panels, cli_cases=len(cli), cli_identical=True,
              frontend_identical=True, output_files_rehashed=output_files,
              retained_spill_files_rehashed=spill_files,
              binary_checks=binary_checks+1, unique_files_hashed=len(cache),
              unrelated_files_preserved=len(unrelated))
(work/'final-qa.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))

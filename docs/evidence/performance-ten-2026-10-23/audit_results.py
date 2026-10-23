#!/usr/bin/env python3
"""Rehash actual final artifacts; independently recalculate all E2E summaries."""
import argparse
import hashlib
import json
import re
import statistics
import subprocess
from pathlib import Path

ROOT = Path('/opt/benchmark/user/repos/mintx')
WORK = ROOT / 'work/performance-ten-20261023'
parser = argparse.ArgumentParser()
parser.add_argument('--allow-incomplete', action='store_true')
args = parser.parse_args()

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()

def report(path):
    return dict(line.split('\t', 1) for line in Path(path).read_text().splitlines() if '\t' in line)

def semantic(values):
    return {k: v for k, v in values.items() if not k.endswith(('_ms', '_ns'))}

def close(a, b):
    assert abs(a-b) < 1e-8, (a, b)

def option(cmd, flag):
    return Path(cmd[cmd.index(flag)+1])

panels = [
    '02-bridge/ab100k', '03-reader/ab100k', '07-terminal/ab100k-k63',
    '08-placement/ab100k', 'combined-ab100k', 'combined-observed100k', 'combined-ab1m',
]
result = {'baseline_commit': json.loads((WORK/'baseline.json').read_text())['commit'],
          'panels': {}, 'skipped_incomplete_panels': [], 'status': 'pass'}
binary_hashes = {}
input_hashes = {}
output_files = 0
for name in panels:
    panel = WORK/name
    if args.allow_incomplete and not (panel/'summary.json').exists():
        result['skipped_incomplete_panels'].append(name)
        result['status'] = 'partial'
        continue
    raw = json.loads((panel/'raw.json').read_text())
    summary = json.loads((panel/'summary.json').read_text())
    rows = raw['rows']
    assert len(rows) == 8 and sum(not r['warmup'] for r in rows) == 6
    for path, digest in raw['inputs'].items():
        if path not in input_hashes:
            input_hashes[path] = sha(path)
        assert input_hashes[path] == digest
    for row in rows:
        cmd = row['cmd']
        binary = cmd[0]
        if binary not in binary_hashes:
            binary_hashes[binary] = sha(binary)
        assert binary_hashes[binary] == row['binary_sha256']
        run = option(cmd, '-o').parent
        actual = {p.name: sha(p) for p in run.iterdir()
                  if p.suffix == '.fa' or p.name == 'confidence.tsv'}
        assert len(actual) == 7 and actual == row['hashes'] == rows[0]['hashes']
        assert report(run/'report.tsv') == row['report']
        assert semantic(row['report']) == semantic(rows[0]['report'])
        assert len(semantic(row['report'])) == 177
        text = (run/'stderr-time.txt').read_text()
        cpu = re.search(r'([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys', text)
        close(float(cpu[2])+float(cpu[3]), row['cpu_s'])
        assert int(re.search(r'(\d+)\s+maximum resident set size', text)[1]) == row['rss_bytes']
        output_files += len(actual)
    recalculated = {}
    for variant in ['baseline', 'candidate']:
        selected = [r for r in rows if r['name'] == variant and not r['warmup']]
        recalculated[variant] = {
            'wall_median_s': statistics.median(r['wall_s'] for r in selected),
            'cpu_median_s': statistics.median(r['cpu_s'] for r in selected),
            'rss_median_bytes': statistics.median(r['rss_bytes'] for r in selected),
        }
        for key, value in recalculated[variant].items():
            close(value, summary[variant][key])
    for label, metric in [('cpu', 'cpu_median_s'), ('wall', 'wall_median_s'), ('rss', 'rss_median_bytes')]:
        close(100*(1-recalculated['candidate'][metric]/recalculated['baseline'][metric]),
              summary[label+'_reduction_percent'])
    paired = []
    for i in range(1, 4):
        b = next(r for r in rows if r['name'] == 'baseline' and r['iteration'] == i)
        c = next(r for r in rows if r['name'] == 'candidate' and r['iteration'] == i)
        paired.append({'iteration': i,
                       'cpu_reduction_percent': 100*(1-c['cpu_s']/b['cpu_s']),
                       'wall_reduction_percent': 100*(1-c['wall_s']/b['wall_s']),
                       'rss_change_bytes': c['rss_bytes']-b['rss_bytes'],
                       'rss_change_percent': 100*(c['rss_bytes']/b['rss_bytes']-1)})
    for a, b in zip(paired, summary['paired_wall_reduction_percent']):
        close(a['wall_reduction_percent'], b)
    assert summary['all_output_hashes_identical'] and summary['all_non_timing_reports_identical']
    assert summary['allowed_report_differences'] == []
    result['panels'][name] = {'runs': 8, 'emitted_files_rehashed': 56, 'report_fields': 177,
                              'measured_medians': recalculated, 'measured_pairs': paired}

cli = json.loads((WORK/'cli-regression/results.json').read_text())
assert len(cli) == 18
cli_files = spill_files = 0
for case in cli:
    assert case['identical']
    pair = case['variants']
    for row in pair:
        cmd = row['cmd']
        assert sha(cmd[0]) == row['binary_sha256']
        run = option(cmd, '-o').parent
        actual = {p.name: sha(p) for p in run.iterdir()
                  if p.is_file() and (p.suffix in ['.fa', '.gfa'] or p.name == 'confidence.tsv')}
        assert actual == row['emitted']
        cli_files += len(actual)
        if case['success']:
            assert semantic(report(run/'report.tsv')) == row['report']
        else:
            text = (run/'stderr.txt').read_text().replace(str(run), '{run}').replace(cmd[0], '{binary}')
            assert text == row['failure_stderr']
        counters = sorted((p for p in (run/'tmp').glob('count-k*') if p.is_dir()),
                          key=lambda p: int(p.name.rsplit('-', 1)[1]))
        spills = {f'{i:02}-{p.name.split("-")[1]}/{f.relative_to(p)}': sha(f)
                  for i, p in enumerate(counters) for f in p.rglob('*')
                  if f.is_file() and f.suffix in ['.obs', '.agg']}
        assert spills == row['spills']
        spill_files += len(spills)
    for field in ['returncode', 'failure_stderr', 'emitted', 'report', 'spills']:
        assert pair[0][field] == pair[1][field]
result['cli'] = {'cases': 18, 'emitted_files_rehashed': cli_files, 'spill_files_rehashed': spill_files}

frontend = json.loads((WORK/'frontend/result.json').read_text())
assert frontend['exit_code'] == 0 and frontend['all_identical']
assert sha(frontend['cmd'][0]) == frontend['binary_sha256']
actual = {name: sha(WORK/'frontend'/name) for name in frontend['output_hashes']}
assert actual == frontend['output_hashes']
assert actual == json.loads((WORK/'combined-ab100k/raw.json').read_text())['rows'][0]['hashes']
assert semantic(report(WORK/'frontend/report.tsv')) == semantic(report(Path(frontend['reference'])/'report.tsv'))
result['frontend'] = {'emitted_files_rehashed': 7, 'report_fields': 177, 'version': frontend['version']}

source = json.loads((WORK/'integrated-source-sha256.json').read_text())
for path, digest in source.items():
    assert sha(ROOT/path) == digest, path
checks = json.loads((WORK/'delivery-checks.json').read_text())
assert all(r['exit_code'] == 0 and r['source_unchanged'] for r in checks)
result['checks'] = checks
result['rust'] = json.loads((WORK/'rust-registration-audit.json').read_text())
assert result['rust']['passed'] == 818
test_counts = {}
for filename, expected in [('baseline-tests.log', 799), ('rust-all.log', 818),
                           ('rust-affected-release.log', 285), ('rust-io-release.log', 7)]:
    counts = re.findall(r'test result: ok\. (\d+) passed; (\d+) failed; (\d+) ignored;',
                        (WORK/filename).read_text())
    assert counts and sum(int(row[0]) for row in counts) == expected, filename
    assert all(int(row[1]) == 0 and int(row[2]) == 0 for row in counts), filename
    test_counts[filename] = expected
result['rust_test_counts_reparsed'] = test_counts
assert 'Ran 1191 tests' in (WORK/'python-unittest.log').read_text()
assert re.search(r'^OK$', (WORK/'python-unittest.log').read_text(), re.M)
result['python_tests_passed'] = 1191
result['source_files_rehashed'] = len(source)
result['source_manifest_sha256'] = sha(WORK/'integrated-source-sha256.json')
result['input_hashes'] = input_hashes
result['binary_hashes'] = binary_hashes
result['panel_emitted_files_rehashed'] = output_files
result['commit_at_audit'] = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
destination = 'preliminary-qa.json' if args.allow_incomplete else 'final-qa.json'
(WORK/destination).write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({'status': result['status'], 'panels': len(result['panels']), 'runs': len(result['panels'])*8,
                  'panel_files': output_files, 'cli': result['cli'], 'frontend': result['frontend'],
                  'source_files': len(source)}, indent=2))

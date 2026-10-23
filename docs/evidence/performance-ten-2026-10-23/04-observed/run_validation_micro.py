#!/usr/bin/env python3
"""Invoke through ../run_locked.py; all cargo and timed work share its lock."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CANDIDATE = Path('/tmp/mintx-perf-20261023/candidate-04')
MICRO = HERE / 'micro'
RAW = HERE / 'raw'
RAW.mkdir(exist_ok=True)

def command(name, args, cwd=CANDIDATE):
    started = time.monotonic()
    with (RAW / f'{name}.log').open('w') as output:
        result = subprocess.run(args, cwd=cwd, stdout=output, stderr=subprocess.STDOUT)
    print(name, result.returncode, round(time.monotonic() - started, 3), flush=True)
    assert result.returncode == 0, (name, RAW / f'{name}.log')

command('format', ['cargo', 'fmt', '--all'])
command('format-check', ['cargo', 'fmt', '--all', '--', '--check'])
command('affected-tests', ['cargo', 'test', '--locked', '-p', 'mintx-cdbg', '-p', 'mintx-v2', '--all-targets'])
command('release-build', ['cargo', 'build', '--locked', '--release', '-p', 'mintx-v2', '--bin', 'mintx-v2'])
command('micro-format', ['cargo', 'fmt'], MICRO)
if not (MICRO / 'Cargo.lock').exists():
    command('micro-lockfile', ['cargo', 'generate-lockfile', '--offline'], MICRO)
command('micro-build', ['cargo', 'build', '--locked', '--release', '--target-dir', '/tmp/mintx-perf-20261023/micro-04-target'], MICRO)

fixture = RAW / 'reads.txt'
sources = [ROOT / 'work/real-rnaseq-drr016127-3m-20260720/data/pilot100k' / f'reads_{i}.fq.gz' for i in (1, 2)]
with fixture.open('w') as output:
    for source in sources:
        with gzip.open(source, 'rt') as fastq:
            for _ in range(2000):
                next(fastq)
                output.write(next(fastq))
                next(fastq)
                next(fastq)

binary = Path('/tmp/mintx-perf-20261023/micro-04-target/release/observed_lookup_micro')
workloads = ['rna-dense-k31', 'rna-sparse-k31', 'rna-empty-k31', 'rna-n-rich-k31', 'rna-dense-k63', 'rna-singletons-k31']
rows = []
summary = {}
for workload in workloads:
    def run(variant, rounds, iteration):
        logfile = RAW / f'{workload}-{iteration}-{variant}.time'
        with logfile.open('w') as error:
            result = subprocess.run(['/usr/bin/time', '-l', str(binary), str(fixture), workload, variant, str(rounds)], stdout=subprocess.PIPE, stderr=error, text=True, check=True)
        row = json.loads(result.stdout)
        rss = re.search(r'(\d+)\s+maximum resident set size', logfile.read_text())
        row.update(iteration=iteration, warmup=iteration == 0, loadavg=os.getloadavg(), rss_bytes=int(rss.group(1)))
        return row
    calibration = run('old', 1, 'calibrate')
    rounds = min(2000, max(1, round(0.25 / calibration['cpu_s'])))
    for i in range(8):
        for variant in (['old', 'new'] if i % 2 == 0 else ['new', 'old']):
            row = run(variant, rounds, i)
            rows.append(row)
            (RAW / 'raw.json').write_text(json.dumps(rows, indent=2) + '\n')
    measured = [row for row in rows if row['workload'] == workload and not row['warmup']]
    stats = {}
    for variant in ['old', 'new']:
        selected = [row for row in measured if row['variant'] == variant]
        stats[variant] = {metric: statistics.median(row[metric] for row in selected) for metric in ['wall_s', 'cpu_s', 'rss_bytes']}
        stats[variant]['wall_min_s'] = min(row['wall_s'] for row in selected)
        stats[variant]['wall_max_s'] = max(row['wall_s'] for row in selected)
    stats['cpu_reduction_percent'] = 100 * (1 - stats['new']['cpu_s'] / stats['old']['cpu_s'])
    stats['wall_reduction_percent'] = 100 * (1 - stats['new']['wall_s'] / stats['old']['wall_s'])
    stats['paired_cpu_reduction_percent'] = [100 * (1 - next(row['cpu_s'] for row in measured if row['iteration'] == i and row['variant'] == 'new') / next(row['cpu_s'] for row in measured if row['iteration'] == i and row['variant'] == 'old')) for i in range(1, 8)]
    stats['paired_cpu_median_reduction_percent'] = statistics.median(stats['paired_cpu_reduction_percent'])
    stats['paired_cpu_positive_count'] = sum(value > 0 for value in stats['paired_cpu_reduction_percent'])
    stats['identical_digest'] = len({row['digest'] for row in measured}) == 1
    stats['identical_index_bytes'] = len({row['index_bytes'] for row in measured}) == 1
    stats['lookups_old'] = measured[0]['old_lookups_per_pass']
    stats['lookups_new'] = measured[0]['new_lookups_per_pass']
    stats['nodes'] = measured[0]['nodes']
    stats['rounds'] = rounds
    assert stats['identical_digest'] and stats['identical_index_bytes']
    summary[workload] = stats
    (HERE / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(workload, json.dumps(stats), flush=True)

metadata = {'candidate': str(CANDIDATE), 'binary': str(CANDIDATE / 'target/release/mintx-v2'), 'input_sha256': hashlib.sha256(fixture.read_bytes()).hexdigest(), 'reads_per_mate': 2000, 'sources': [str(source) for source in sources], 'environment': str(HERE.parent / 'environment.json'), 'binary_sha256': hashlib.sha256((CANDIDATE / 'target/release/mintx-v2').read_bytes()).hexdigest(), 'candidate_source_sha256': hashlib.sha256((CANDIDATE / 'crates/mintx-cdbg/src/lib.rs').read_bytes()).hexdigest(), 'frozen_source_sha256': hashlib.sha256((MICRO / 'src/frozen.rs').read_bytes()).hexdigest(), 'clock': 'CLOCK_PROCESS_CPUTIME_ID=12 on macOS; excludes graph construction and warmup', 'repetitions': '1 warmup pair + 7 measured alternating pairs; each process additionally warms one complete pass'}
(HERE / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')

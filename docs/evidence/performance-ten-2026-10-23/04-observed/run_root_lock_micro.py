#!/usr/bin/env python3
"""Formal micro recheck: run only through ../run_locked.py."""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CANDIDATE = Path('/tmp/mintx-perf-20261023/candidate-04')
MICRO = HERE / 'micro'
ARCHIVE = HERE / 'pre-root-lock'
RAW = HERE / 'raw'
RAW.mkdir(exist_ok=True)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def packages(path):
    # Cargo's generated lockfile has flat string keys before each dependencies
    # array. Preserve checksum/source in addition to dependency versions.
    result = {}
    for block in path.read_text().split('[[package]]')[1:]:
        fields = dict(re.findall(r'^(name|version|source|checksum) = "([^"]*)"$', block, re.M))
        assert fields['name'] not in result, 'duplicate-name lock entries need explicit version selection'
        result[fields['name']] = fields
    return result


def command(name, args, cwd=MICRO, capture=False):
    started = time.monotonic()
    result = subprocess.run(args, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    (RAW / f'{name}.stdout').write_text(result.stdout)
    (RAW / f'{name}.stderr').write_text(result.stderr)
    print(name, result.returncode, round(time.monotonic() - started, 3), flush=True)
    assert result.returncode == 0, (name, result.stderr)
    return result.stdout if capture else None


source_hashes = {name: sha(MICRO / name) for name in ['Cargo.toml', 'src/main.rs', 'src/frozen.rs']}
assert source_hashes == json.loads((ARCHIVE / 'source-hashes.json').read_text())
root_lock_hash = sha(ROOT / 'Cargo.lock')
production_binary = CANDIDATE / 'target/release/mintx-v2'
production_binary_hash = sha(production_binary)
candidate_source_hash = sha(CANDIDATE / 'crates/mintx-cdbg/src/lib.rs')
patch_hash = sha(HERE / 'candidate.patch')
old_metadata = json.loads((ARCHIVE / 'metadata.json').read_text())
assert production_binary_hash == old_metadata['binary_sha256']
assert candidate_source_hash == old_metadata['candidate_source_sha256']
assert patch_hash == old_metadata['candidate_patch_sha256']

# Seed exactly the production/root lock, then permit only adapting its package
# set to this standalone project. Cargo retains the already-resolved versions.
shutil.copy2(ROOT / 'Cargo.lock', MICRO / 'Cargo.lock')
metadata_text = command('root-lock-metadata', ['cargo', 'metadata', '--offline', '--format-version', '1'], capture=True)
root_packages = packages(ROOT / 'Cargo.lock')
micro_packages = packages(MICRO / 'Cargo.lock')
relevant = {name: fields for name, fields in micro_packages.items() if name != 'observed_lookup_micro'}
assert all(fields == root_packages[name] for name, fields in relevant.items()), (root_packages, micro_packages)
assert relevant['anyhow']['version'] == '1.0.103'
dependency_check = {'root_lock_sha256': root_lock_hash, 'micro_lock_sha256': sha(MICRO / 'Cargo.lock'), 'all_relevant_dependencies_match_root': True, 'dependencies': relevant, 'screen_anyhow_version': packages(ARCHIVE / 'micro/Cargo.lock')['anyhow']['version'], 'source_hashes': source_hashes, 'source_unchanged_from_screen': True}
(HERE / 'dependency_versions.json').write_text(json.dumps(dependency_check, indent=2) + '\n')
command('root-lock-micro-build', ['cargo', 'build', '--locked', '--offline', '--release', '--target-dir', '/tmp/mintx-perf-20261023/micro-04-root-lock-target'])
assert sha(MICRO / 'Cargo.lock') == dependency_check['micro_lock_sha256']
fixture = RAW / 'reads.txt'
shutil.copy2(ARCHIVE / 'raw/reads.txt', fixture)
assert sha(fixture) == old_metadata['input_sha256']
sources = [Path(source) for source in old_metadata['sources']]

binary = Path('/tmp/mintx-perf-20261023/micro-04-root-lock-target/release/observed_lookup_micro')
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

assert source_hashes == {name: sha(MICRO / name) for name in source_hashes}
assert root_lock_hash == sha(ROOT / 'Cargo.lock')
assert production_binary_hash == sha(production_binary)
assert candidate_source_hash == sha(CANDIDATE / 'crates/mintx-cdbg/src/lib.rs')
assert patch_hash == sha(HERE / 'candidate.patch')
metadata = {'status': 'formal root-lock recheck', 'candidate': str(CANDIDATE), 'binary': str(production_binary), 'binary_sha256': production_binary_hash, 'candidate_source_sha256': candidate_source_hash, 'candidate_patch_sha256': patch_hash, 'micro_binary': str(binary), 'micro_binary_sha256': sha(binary), 'source_hashes': source_hashes, 'sources_unchanged_from_screen': True, 'input_sha256': sha(fixture), 'sources': [str(source) for source in sources], 'reads_per_mate': 2000, 'root_lock_sha256': root_lock_hash, 'micro_lock_sha256': sha(MICRO / 'Cargo.lock'), 'all_relevant_dependencies_match_root': True, 'dependency_versions': relevant, 'environment': str(HERE.parent / 'environment.json'), 'clock': 'CLOCK_PROCESS_CPUTIME_ID=12 on macOS; excludes graph construction and warmup', 'repetitions': '1 warmup pair + 7 measured alternating pairs; each process additionally warms one complete pass', 'production_binary_and_affected_tests_rerun': False}
(HERE / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
print('formal root-lock micro recheck complete; production and Rust sources unchanged', flush=True)

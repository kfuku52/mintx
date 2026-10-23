#!/usr/bin/env python3
"""Run under ../run_locked.py; source binaries deliberately omit allocation instrumentation."""
import gzip
import hashlib
import json
import os
import platform
import random
import re
import statistics
import subprocess
import time
from pathlib import Path

ROOT = Path('/opt/benchmark/user/repos/mintx')
OUT = Path(__file__).resolve().parent
LAB = Path('/tmp/mintx-perf-20261023')
DATA = ROOT / 'work/real-rnaseq-drr016127-3m-20260720/data/pilot100k'
SCRATCH = LAB / 'reader03-data'
SCRATCH.mkdir(exist_ok=True)
BIN = {}

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for data in iter(lambda: f.read(1048576), b''):
            h.update(data)
    return h.hexdigest()

for name in ['baseline', 'candidate']:
    source = LAB / ('baseline' if name == 'baseline' else 'candidate-03')
    project = LAB / f'reader03-{name}'
    (project / 'src').mkdir(parents=True, exist_ok=True)
    (project / 'src/main.rs').write_bytes((OUT / 'reader_scan.rs').read_bytes())
    (project / 'Cargo.toml').write_text(f'''[package]
name = "reader03-{name}"
version = "0.1.0"
edition = "2021"
[workspace]
[dependencies]
anyhow = "1.0"
mintx-io = {{ path = "{source}/crates/mintx-io" }}
[features]
alloc-count = []
[profile.release]
lto = "thin"
codegen-units = 1
panic = "abort"
''')
    # Seed with the repository lock so the standalone micro does not silently
    # resolve newer cached dependency versions. Cargo may prune unrelated root
    # packages on the first offline build; feature rebuilds remain --locked.
    (project / 'Cargo.lock').write_text((source / 'Cargo.lock').read_text() + f'''
[[package]]
name = "reader03-{name}"
version = "0.1.0"
dependencies = [
 "anyhow",
 "mintx-io",
]
''')
    with (OUT / f'build-{name}.log').open('w') as log:
        for feature in [False, True]:
            cmd = ['cargo', 'build', '--release', '--offline', '--manifest-path', str(project / 'Cargo.toml')]
            if feature:
                cmd += ['--locked', '--features', 'alloc-count']
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
            for dependency in ['anyhow', 'flate2', 'miniz_oxide', 'crc32fast', 'cfg-if', 'simd-adler32', 'adler2']:
                pattern = rf'name = "{dependency}"\nversion = "([^"]+)"'
                expected = re.search(pattern, (source / 'Cargo.lock').read_text()).group(1)
                actual = re.search(pattern, (project / 'Cargo.lock').read_text()).group(1)
                assert expected == actual, (name, dependency, expected, actual)
            binary = project / f'target/release/reader03-{name}'
            dest = SCRATCH / f'{name}-{"alloc" if feature else "scan"}'
            dest.write_bytes(binary.read_bytes())
            dest.chmod(0o755)
            BIN[name, feature] = dest

inputs = {}
for mode in ['gzip', 'plain']:
    inputs[mode] = []
    for mate in [1, 2]:
        compressed = DATA / f'reads_{mate}.fq.gz'
        path = compressed
        if mode == 'plain':
            path = SCRATCH / f'reads_{mate}.fq'
            with gzip.open(compressed, 'rb') as source, path.open('wb') as output:
                for data in iter(lambda: source.read(1048576), b''):
                    output.write(data)
        inputs[mode].append(path)

rows = []
for mode in ['gzip', 'plain']:
    for iteration in range(8):
        for name in (['baseline', 'candidate'] if iteration % 2 == 0 else ['candidate', 'baseline']):
            cmd = [str(BIN[name, False]), 'scan', '3', *map(str, inputs[mode])]
            start = time.perf_counter()
            result = subprocess.run(['/usr/bin/time', '-l', *cmd], capture_output=True, text=True, check=True)
            wall = time.perf_counter() - start
            rss = int(re.search(r'(\d+)\s+maximum resident set size', result.stderr).group(1))
            cpu = re.search(r'([\d.]+) real\s+([\d.]+) user\s+([\d.]+) sys', result.stderr)
            rows.append({'mode': mode, 'name': name, 'iteration': iteration, 'warmup': iteration == 0,
                         'wall_s': wall, 'rss_bytes': rss, 'stdout': result.stdout,
                         'user_s': float(cpu[2]) if cpu else None, 'sys_s': float(cpu[3]) if cpu else None,
                         'cpu_s': float(cpu[2]) + float(cpu[3]) if cpu else None,
                         'stderr': result.stderr, 'cmd': cmd, 'loadavg': os.getloadavg()})
            (OUT / 'reader-raw.json').write_text(json.dumps(rows, indent=2) + '\n')
            print(mode, name, iteration, round(wall, 6), rss, flush=True)

allocations = []
for mode in ['gzip', 'plain']:
    for name in ['baseline', 'candidate']:
        cmd = [str(BIN[name, True]), 'scan', '1', *map(str, inputs[mode])]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        counts = re.search(r'allocation_calls=(\d+) allocation_bytes=(\d+)', result.stderr)
        allocations.append({'mode': mode, 'name': name, 'calls': int(counts[1]), 'bytes': int(counts[2]),
                            'cmd': cmd, 'stdout': result.stdout, 'stderr': result.stderr})

valid = b'@r1/1 comment\r\n acg \r\ntu\r\n+\r\n I\r\nI! \r\n'
other = b'@r2/2\nNNGTC\n+\n12345\n'
fixtures = {
    'empty.fa': b'', 'blank.fa': b'\n \r\n\t\n',
    'mixed.fa': b'\n>one comment\r\nacg\r\n\r\ntu\r\n>two\nU\n@three comment\nNN\n+\n!!',
    'multiline.fq': valid + other, 'empty-header.fa': b'>\r\nAC\n> \t\nN',
    'repeat-crlf.fa': b'>r\r\r\nACG\r\r\n',
    'bad-header.fa': b'\n\r\ninvalid\r\n',
    'bad-after-record.fq': b'@r\nA\n+\n!\n\ninvalid\n',
    'empty-seq.fq': b'@r\n+\n', 'no-plus.fq': b'@r\nACG\n',
    'short-quality.fq': b'@r\nACG\n+\nII\n', 'long-quality.fq': b'@r\nACG\n+\nIIII\n',
    'bad-utf8.fa': b'>r\nA\xff\n',
    'concatenated.fq.gz': gzip.compress(valid) + gzip.compress(other),
    'truncated.fq.gz': gzip.compress(valid)[:-5],
    'bad-crc.fq.gz': gzip.compress(valid)[:-8] + b'\0' * 8,
}
rng = random.Random(20261023)
for index in range(128):
    # Valid/mutated multiline FASTQ exercises the old parser's exact boundaries,
    # including malformed data that it intentionally does not diagnose early.
    length = rng.randrange(1, 301)
    seq = bytes(rng.choice(b'ACGTUacgtunN') for _ in range(length))
    qual = bytes(rng.choice(b' !+@I~') for _ in range(length))
    newline = rng.choice([b'\n', b'\r\n'])
    split = rng.randrange(length + 1)
    lines = [b'', f'@random{index} comment'.encode(), seq[:split], seq[split:], b'+ comment', qual]
    data = bytearray(newline.join(lines) + rng.choice([b'', newline]))
    if index % 2:
        data[rng.randrange(len(data))] = rng.choice(b'\r\n>@+\xff')
    fixtures[f'random-{index:03d}.fq'] = bytes(data)
checks = []
for label, data in fixtures.items():
    path = SCRATCH / label
    path.write_bytes(data)
    results = []
    for name in ['baseline', 'candidate']:
        result = subprocess.run([str(BIN[name, False]), 'dump', '1', str(path)], capture_output=True)
        results.append({'name': name, 'exit': result.returncode, 'stdout_hex': result.stdout.hex(),
                        'stderr': result.stderr.decode(errors='backslashreplace')})
    fields = ['exit', 'stdout_hex', 'stderr']
    identical = all(results[0][field] == results[1][field] for field in fields)
    checks.append({'fixture': label, 'identical': identical, 'results': results})
    assert identical, label

for mode, paths in inputs.items():
    dumps = []
    for name in ['baseline', 'candidate']:
        path = SCRATCH / f'{mode}-{name}.dump'
        with path.open('wb') as output:
            subprocess.run([str(BIN[name, False]), 'dump', '1', *map(str, paths)], stdout=output, check=True)
        dumps.append(path)
    # Exact byte comparison includes every ID, base, quality byte, and FASTA/FASTQ tag.
    with dumps[0].open('rb') as left, dumps[1].open('rb') as right:
        while True:
            a, b = left.read(1048576), right.read(1048576)
            assert a == b, mode
            if not a:
                break
    checks.append({'fixture': f'real100k-{mode}', 'identical': True, 'sha256': sha(dumps[0]),
                   'bytes': dumps[0].stat().st_size})

summary = {'environment': {'platform': platform.platform(), 'python': platform.python_version(),
                           'rustc': subprocess.check_output(['rustc', '-Vv'], text=True),
                           'baseline': subprocess.check_output(['git', 'rev-parse', 'beee8d9'], cwd=ROOT, text=True).strip(),
                           'root_cargo_lock_sha256': sha(LAB / 'baseline/Cargo.lock'),
                           'dependencies': {dep: re.search(rf'name = "{dep}"\nversion = "([^"]+)"',
                                            (LAB / 'baseline/Cargo.lock').read_text()).group(1)
                                            for dep in ['anyhow', 'flate2', 'miniz_oxide', 'crc32fast', 'cfg-if', 'simd-adler32', 'adler2']}},
           'inputs': {mode: {str(p): sha(p) for p in paths} for mode, paths in inputs.items()},
           'allocations': allocations, 'fixtures': checks}
for mode in inputs:
    data = {}
    for name in ['baseline', 'candidate']:
        selected = [r for r in rows if r['mode'] == mode and r['name'] == name and not r['warmup']]
        data[name] = {'wall_median_s': statistics.median(r['wall_s'] for r in selected),
                      'wall_min_s': min(r['wall_s'] for r in selected), 'wall_max_s': max(r['wall_s'] for r in selected),
                      'cpu_median_s': statistics.median(r['cpu_s'] for r in selected),
                      'rss_median_bytes': statistics.median(r['rss_bytes'] for r in selected)}
    paired = []
    for iteration in range(1, 8):
        pair = {r['name']: r for r in rows if r['mode'] == mode and r['iteration'] == iteration}
        paired.append(100 * (1 - pair['candidate']['wall_s'] / pair['baseline']['wall_s']))
    data['wall_reduction_pct'] = 100 * (1 - data['candidate']['wall_median_s'] / data['baseline']['wall_median_s'])
    data['cpu_reduction_pct'] = 100 * (1 - data['candidate']['cpu_median_s'] / data['baseline']['cpu_median_s'])
    data['paired_wall_reduction_pct'] = paired
    data['scan_outputs_identical'] = len({r['stdout'] for r in rows if r['mode'] == mode}) == 1
    summary[mode] = data
(OUT / 'reader-summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2), flush=True)

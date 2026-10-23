#!/usr/bin/env python3
"""Compare real CLI behavior, emitted data and retained spill files."""
import argparse
import fcntl
import gzip
import hashlib
import json
import random
import shutil
import subprocess
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('--baseline', required=True)
p.add_argument('--candidate', required=True)
p.add_argument('--out', required=True)
p.add_argument('--allow-report-field', action='append', default=[])
a = p.parse_args()
out = Path(a.out).resolve()
out.mkdir(parents=True, exist_ok=True)
rng = random.Random(20261023)
reference = ''.join(rng.choice('ACGT') for _ in range(1600))
alternate = reference[:700] + 'AACCGGTTAACCGGTT' + reference[716:]
def rc(sequence):
    return sequence.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
left, right = [], []
for i in range(400):
    seq = reference if i % 3 else alternate
    start = rng.randrange(1200)
    l, r = seq[start:start+101], rc(seq[start+160:start+262])
    if i % 31 == 0:
        l = l[:40] + 'N' + l[41:]
    left.append(f'@r{i}/1\n{l}\n+\n' + ('I' if i % 13 else '!') * len(l) + '\n')
    right.append(f'@r{i}/2\n{r}\n+\n' + 'I' * len(r) + '\n')
data = out/'inputs'
data.mkdir(exist_ok=True)
for name, text in [('left.fq', ''.join(left)), ('right.fq', ''.join(right)),
                   ('empty.fq', ''), ('short.fq', '@short\nACN\n+\nIII\n'),
                   ('broken.fq', '@broken\nACGT\n+\nII\n'),
                   ('multiline.fq', '@multi id\r\nacgtUacg\r\nTNacgT\r\n+ multi\r\nIIIIIII\r\nIIIIIII\r\n'),
                   ('fasta.fa', '>fasta description\n' + reference[:500].lower().replace('t','u') + '\n' + reference[500:] + '\n'),
                   ('bad-header.fq', 'not a header\n')]:
    (data/name).write_text(text)
    (data/(name+'.gz')).write_bytes(gzip.compress(text.encode(), mtime=0))
cases = []
for k in [3, 27, 28, 29, 32, 33, 63]:
    cases.append((f'paired-k{k}', ['-k', str(k), '--threads', '8',
        '--buckets', '8', '--max-bucket-records', '1000000', '-2', str(data/'right.fq.gz')], 'left.fq.gz', True))
cases += [
    ('spill-keep', ['-k', '27', '--buckets', '2', '--max-bucket-records', '512', '--keep-temps', '-2', str(data/'right.fq')], 'left.fq', True),
    ('single', ['-k', '27', '--buckets', '8', '--threads', '1'], 'left.fq', True),
    ('balanced', ['--balanced', '--threads', '8', '-2', str(data/'right.fq.gz')], 'left.fq.gz', True),
    ('observed-edges', ['--balanced', '--observed-edges', '--threads', '8', '-2', str(data/'right.fq.gz')], 'left.fq.gz', True),
    ('fasta', ['--balanced', '--threads', '1'], 'fasta.fa', True),
    ('multiline', ['--buckets', '8', '-k', '3'], 'multiline.fq.gz', True),
    ('bad-header', ['--buckets', '8'], 'bad-header.fq', False),
    ('empty', ['--buckets', '8'], 'empty.fq', True),
    ('short', ['--buckets', '8'], 'short.fq.gz', True),
    ('invalid-k', ['-k', '64', '--buckets', '8'], 'left.fq', False),
    ('truncated-fastq', ['--buckets', '8'], 'broken.fq.gz', False),
]
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def emitted(run):
    return {str(f.relative_to(run)): sha(f) for f in run.iterdir()
            if f.is_file() and (f.suffix in ['.fa', '.gfa'] or f.name == 'confidence.tsv')}
results = []
with Path('/tmp/mintx-perf-20261023/benchmark.lock').open('w') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    for name, args, input_name, success in cases:
        pair = []
        minimum_length = max(30, int(args[args.index('-k') + 1]) if '-k' in args else 27)
        for variant in ['baseline', 'candidate']:
            run = out/name/variant
            if run.exists():
                shutil.rmtree(run)
            run.mkdir(parents=True, exist_ok=True)
            cmd = [str(Path(getattr(a, variant)).resolve()), '-1', str(data/input_name),
                   '-o', str(run/'transcripts.fa'), '--report', str(run/'report.tsv'),
                   '--confidence', str(run/'confidence.tsv'), '--tier-prefix', str(run/'tier'),
                   '--gfa', str(run/'graph.gfa'), '--work-dir', str(run/'tmp'), '--min-len', str(minimum_length)] + args
            r = subprocess.run(cmd, capture_output=True, text=True)
            (run/'stderr.txt').write_text(r.stderr)
            (run/'stdout.txt').write_text(r.stdout)
            assert (r.returncode == 0) == success, (name, variant, r.returncode, r.stderr)
            semantic = {}
            if success:
                semantic = dict(line.split('\t', 1) for line in (run/'report.tsv').read_text().splitlines()
                                if '\t' in line and not line.split('\t', 1)[0].endswith('_ms') and line.split('\t', 1)[0] not in a.allow_report_field)
            # The counter's parent directory contains a PID and nanosecond
            # nonce. Compare invocation order, bucket/chunk names and bytes.
            counters = sorted((d for d in (run/'tmp').glob('count-k*') if d.is_dir()),
                              key=lambda d: int(d.name.rsplit('-', 1)[1]))
            spills = {f'{i:02}-{d.name.split("-")[1]}/{f.relative_to(d)}': sha(f)
                      for i, d in enumerate(counters) for f in d.rglob('*')
                      if f.is_file() and f.suffix in ['.obs', '.agg']}
            failure_stderr = None if success else r.stderr.replace(str(run), '{run}').replace(str(Path(getattr(a, variant)).resolve()), '{binary}')
            pair.append(dict(variant=variant, returncode=r.returncode, failure_stderr=failure_stderr, emitted=emitted(run),
                             report=semantic, spills=spills, cmd=cmd,
                             binary_sha256=sha(Path(getattr(a, variant)))))
        for field in ['returncode', 'failure_stderr', 'emitted', 'report', 'spills']:
            assert pair[0][field] == pair[1][field], (name, field)
        results.append(dict(case=name, success=success, identical=True, variants=pair))
        (out/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, 'identical', flush=True)

#!/usr/bin/env python3
import fcntl
import hashlib
import json
import subprocess
from pathlib import Path

root = Path('/opt/benchmark/user/repos/mintx')
out = root/'work/performance-adoption-20261022/frontend'
out.mkdir(exist_ok=True)
data = root/'work/real-rnaseq-drr016127-3m-20260720/data/pilot100k'
reference = root/'work/performance-adoption-20261022/proposal07-ab100k/baseline-0'
cmd = [str(root/'target/release/mintx'), 'assemble', '--engine', 'v2', '--v2-balanced',
       '--v2-threads', '8', '-1', str(data/'reads_1.fq.gz'), '-2', str(data/'reads_2.fq.gz'),
       '-o', str(out/'transcripts.fa'), '--report', str(out/'report.tsv'),
       '--component-confidence', str(out/'confidence.tsv'), '--v2-tier-prefix', str(out/'tier'),
       '--work-dir', str(out/'tmp')]
with Path('/tmp/mintx-perf-20261022/benchmark.lock').open('w') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    r = subprocess.run(cmd, capture_output=True, text=True)
    (out/'stderr.txt').write_text(r.stderr)
    assert r.returncode == 0, r.stderr
def files(p):
    return {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in p.iterdir()
            if f.is_file() and (f.suffix == '.fa' or f.name == 'confidence.tsv')}
def report(p):
    return dict(line.split('\t', 1) for line in (p/'report.tsv').read_text().splitlines()
                if '\t' in line and not line.split('\t', 1)[0].endswith('_ms'))
assert files(out) == files(reference)
assert report(out) == report(reference)
result = dict(cmd=cmd, exit_code=r.returncode, output_hashes=files(out),
              semantic_report_fields=len(report(out)), all_identical=True,
              reference=str(reference),
              binary_sha256=hashlib.sha256((root/'target/release/mintx').read_bytes()).hexdigest(),
              version=subprocess.check_output([str(root/'target/release/mintx'), '--version'], text=True).strip())
(out/'result.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))

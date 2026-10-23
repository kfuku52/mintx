#!/usr/bin/env python3
"""Package completed review evidence and verify local report links and hashes."""
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path('/opt/benchmark/user/repos/mintx')
WORK = ROOT/'work/performance-ten-20261023'
DEST = ROOT/'docs/evidence/performance-ten-2026-10-23'
qa = json.loads((WORK/'final-qa.json').read_text())
assert qa['status'] == 'pass' and len(qa['panels']) == 7
commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
assert qa['commit_at_audit'] == commit != qa['baseline_commit']
(WORK/'review-closure.md').write_text(f'''# Parent integration decision and review closure

Validated source commit: `{commit}`. Baseline: `{qa['baseline_commit']}`.

Adopt 01, 02, 03, 04, 05, singleton-only 06, 07 and minimum-window-only 10 for their demonstrated local CPU/allocation or index-capacity improvements. Reject 08 after real 100k regression, and 09 after lookup/build regression. The shared-ingest ring and general reverse-containment variants are not included. Source remains exactly the measured 38-file manifest; no source changed after testing.

All final pipeline panels are complete and audited in final-qa.json: 56 runs, 392 emitted files, 177 non-timing report fields per run. Rehashed CLI output files: {qa['cli']['emitted_files_rehashed']}; rehashed spill files: {qa['cli']['spill_files_rehashed']}. The normal frontend also matches. Rust 818, affected-release 285+7, Python 1191 (no skip), formatting and release builds passed. These are actual completed checks, not the initial plan.

The combined changes reduce CPU work on the measured pipeline conditions. Physical peak RSS increases in standard100k and may vary by condition; its cause is not established by the source audit. Allocation-request reductions and narrower retained keys do not prove total-RSS improvement. Adoption accepts the recorded RAM tradeoff for the measured CPU gains, without claiming global RAM or wall-time guarantees. See the final report's medians and individual pairs; no timing/memory result is discarded as noise merely because it is unfavorable.

Review closure:

- 02 parent reran the untransferred child sessions; permanent max_hops32/33 and zero-base-budget behavior executed in full tests.
- 03 and 04 standalone micro screens were superseded by root-lock comparisons. 04 source/patch/production binary hashes did not change during its repeat.
- 07 matched wrapper inlining before final lookup results and passed wide-k63 real-input equivalence. Counting-allocator construction timing remains qualified.
- 08 corrected test module registration and passed its new tests before rejection. No rejected 08 source is in the measured integration.
- Report reviewer independently confirmed completed counts and arithmetic. Its two wording requests are applied: 01 improvements limited to k21/31/33, k63 unchanged; 10 stack frame explicitly arm64 micro.
- Correctness, methods and RAM reviewers' historical reports remain intact. Their pending-at-review issues are closed by the final parent artifacts above, not by silently rewriting earlier evidence.

No remote push, dependency/version change, or unrelated source edit forms part of these local commits.
''')
subprocess.run(['python3', str(WORK/'render_report.py')], cwd=ROOT, check=True)
subprocess.run(['python3', str(WORK/'collect_evidence.py')], cwd=ROOT, check=True)

# Assert generated report/README links resolve. Other historical reports contain
# original /tmp/work paths; those remain documented reproducibility context.
checked = 0
for path in [ROOT/'docs/performance_ten_proposals_2026-10-23.md', DEST/'README.md']:
    for target in re.findall(r'\]\(([^)]+)\)', path.read_text()):
        if '://' in target or target.startswith('#'):
            continue
        assert (path.parent/target.split('#', 1)[0]).exists(), (path, target)
        checked += 1
for path in [ROOT/'docs/performance_ten_proposals_2026-10-23.md', DEST/'README.md', WORK/'review-closure.md']:
    assert all(line == line.rstrip() for line in path.read_text().splitlines()), path
hashes = {str(p.relative_to(DEST)): hashlib.sha256(p.read_bytes()).hexdigest()
          for p in sorted(DEST.rglob('*')) if p.is_file() and p != DEST/'manifest-sha256.json'}
(DEST/'manifest-sha256.json').write_text(json.dumps(hashes, indent=2)+'\n')
for name, digest in hashes.items():
    assert hashlib.sha256((DEST/name).read_bytes()).hexdigest() == digest
assert not any(p.suffix in {'.fa', '.fq', '.gz', '.gfa'} for p in DEST.rglob('*') if p.is_file())
print(json.dumps({'source_commit': commit, 'manifest_files': len(hashes), 'checked_local_links': checked,
                  'total_bytes': sum(p.stat().st_size for p in DEST.rglob('*') if p.is_file())}, indent=2))

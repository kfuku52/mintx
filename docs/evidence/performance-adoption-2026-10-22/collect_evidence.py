#!/usr/bin/env python3
"""Collect review evidence, excluding reads, FASTAs, executables and targets."""
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

root = Path('/opt/benchmark/user/repos/mintx')
work = root/'work/performance-adoption-20261022'
dest = root/'docs/evidence/performance-adoption-2026-10-22'
dest.mkdir(parents=True, exist_ok=True)
def copy(source, target=None):
    source = work/source
    target = dest/(target or source.relative_to(work))
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)

for name in ['ab_benchmark.py', 'validate_cli.py', 'validate_frontend.py', 'audit_results.py',
             'profile_baseline.py', 'finish_validation.sh', 'environment.json',
             'source-files-sha256.json', 'final-qa.json', 'collect_evidence.py',
             'adoption-validation-plan-review.md', 'bottleneck-static-review.md',
             'integration-review-07-08.md', 'integration-review-10.md', 'integration-review-graph.md', 'final-report-review.md',
             'rust-fmt.log', 'rust-workspace-tests.log', 'rust-affected-release-tests.log',
             'release-build.log', 'standalone-build.log', 'python-compileall.log', 'python-tests.log',
             'main-proposal07-tests.log', 'main-proposal08-tests.log', 'main-proposal10-tests-final.log',
             'main-graph-tests.log', 'cli-regression.log', 'cli-fixture-correction.log', 'cli-nonce-correction.log',
             'integrated-patch-check.json', 'minimap2-setup.log', 'minimap2-submodule.log',
             'minimap2-build.log', 'minimap2-environment.json', 'minimap2-arm64-build.patch',
             'minimap2-x86-flags-failure.log', 'minimap2-guard-failure.log', 'python-live-minimap2.log']:
    copy(name)
for panel in ['proposal07-ab100k', 'proposal08-ab100k', 'graph-ab100k', 'combined-ab100k', 'combined-ab1m']:
    for name in ['raw.json', 'summary.json']:
        copy(f'{panel}/{name}')
copy('graph-ab100k/stage-summary.json')
for name in ['index_probe.rs', 'build_probes.py', 'micro.py', 'micro-raw.json', 'micro-summary.json']:
    copy('proposal07-micro/'+name)
for name in ['micro.rs', 'raw.csv', 'summary.json']:
    copy('proposal08-micro/'+name)
for name in ['report.md', 'result.json', 'final-source-sha256.json', 'lightweight-helper-delta.patch',
             'micro-raw.json', 'micro-summary.json', 'micro-recheck-raw.json', 'micro-recheck-summary.json',
             'make_probe.py', 'perf_single_chunk.rs', 'microbench.py', 'recheck_unfit.py',
             'tests-final.log', 'build-final.log', 'ab100k/raw.json', 'ab100k/summary.json',
             'pre-lightweight-helper/sha256.json', 'pre-lightweight-helper/candidate.patch',
             'pre-lightweight-helper/micro-raw.json', 'pre-lightweight-helper/micro-summary.json',
             'pre-lightweight-helper/micro-recheck-raw.json', 'pre-lightweight-helper/micro-recheck-summary.json']:
    copy('proposal10/'+name)
for name in ['validation.json', 'test-debug.log', 'test-release.log', 'fmt-check.log',
             'build-release.log', 'patch-check.log', 'report.md', 'validate.py', 'candidate.patch',
             'production.diff', 'lookup_refinement_tests.rs', 'source.json', 'source-diff-summary.json', 'binary.json']:
    source = work/'graph-lookup-refinement'/name
    if source.exists():
        copy('graph-lookup-refinement/'+name)
for name in ['run.json', 'top-summary.txt']:
    copy('profile-baseline/'+name)
copy('cli-regression/results.json')
copy('frontend/result.json')
for name, commit in [('proposal07', 'ac76499'), ('proposal08', '16cd146'),
                     ('graph', 'b7998c9'), ('proposal10', 'd45ceac')]:
    (dest/f'{name}-integrated.patch').write_bytes(subprocess.check_output(['git', 'show', '--format=', commit], cwd=root))
shutil.copy2('/tmp/mintx-perf-20261022/run_locked.py', dest/'run_locked.py')
manifest = {str(f.relative_to(dest)): hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(dest.rglob('*')) if f.is_file() and f.name != 'manifest-sha256.json'}
(dest/'manifest-sha256.json').write_text(json.dumps(manifest, indent=2)+'\n')
print(f'Collected {len(manifest)+1} evidence files')

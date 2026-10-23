#!/usr/bin/env python3
from pathlib import Path
import subprocess, time, json

here = Path(__file__).resolve().parent
candidate = Path('/tmp/mintx-perf-20261023/candidate-06')
commands = [
    ['cargo', 'fmt', '--all'],
    ['cargo', 'fmt', '--all', '--', '--check'],
    ['cargo', 'test', '--locked', '-p', 'mintx-infer'],
    ['cargo', 'test', '--locked', '--release', '-p', 'mintx-infer'],
    ['rustc', '--version'],
]
results = []
for index, command in enumerate(commands):
    start = time.perf_counter()
    path = here / ('tests/%02d.log' % index)
    with path.open('w') as log:
        result = subprocess.run(command, cwd=candidate, stdout=log, stderr=subprocess.STDOUT)
    results.append({'command': command, 'wall_s': time.perf_counter()-start, 'returncode': result.returncode, 'log': str(path)})
    (here / 'tests/summary.json').write_text(json.dumps(results, indent=2)+'\n')
    if result.returncode: raise SystemExit(result.returncode)

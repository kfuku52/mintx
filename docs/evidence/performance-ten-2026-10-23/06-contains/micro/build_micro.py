#!/usr/bin/env python3
"""Embed the unchanged production function, with identical OrientedUnitig layout."""
from pathlib import Path
import subprocess

out = Path(__file__).resolve().parent
root = Path('/tmp/mintx-perf-20261023')

def extract(text, name):
    start = text.index('\nfn ' + name + '(') + 1
    pos = text.index('{', start)
    depth = 1
    end = pos + 1
    while depth:
        depth += (text[end] == '{') - (text[end] == '}')
        end += 1
    return text[start:end]

for variant in ['baseline', 'candidate-06']:
    function = extract((root / variant / 'crates/mintx-infer/src/lib.rs').read_text(), 'contains_path')
    body = (out / 'harness.rs').read_text().replace('// PRODUCTION_FUNCTION', '#[inline(never)]\n' + function)
    source = out / (variant + '.rs')
    source.write_text(body)
    for suffix, flags in [('', []), ('-alloc', ['--cfg', 'count_allocations'])]:
        subprocess.run(['rustc', '--edition=2021', '-A', 'dead_code', '-C', 'opt-level=3', '-C', 'codegen-units=1', *flags, str(source), '-o', str(out / (variant + suffix))], check=True)
initial = out.parent / 'raw/baseline-before-change.json'
if not initial.exists():
    initial.write_bytes(subprocess.check_output([str(out / 'baseline'), 'reverse_short', '1000000']))

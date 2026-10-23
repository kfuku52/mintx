#!/usr/bin/env python3
from pathlib import Path

here = Path(__file__).resolve().parent
baseline = Path('/tmp/mintx-perf-20261023/baseline/crates/mintx-infer/src/lib.rs').read_text()
dest = Path('/tmp/mintx-perf-20261023/candidate-06/crates/mintx-infer/src')

def extract(name):
    start = baseline.index('\nfn ' + name + '(') + 1
    brace = baseline.index('{', start)
    depth, end = 1, brace + 1
    while depth:
        depth += (baseline[end] == '{') - (baseline[end] == '}')
        end += 1
    return baseline[start:end]

old = extract('contains_path')
new = old[:old.index('    let reverse = needle')] + '''    if needle.len() == 1 {
        return container.contains(&needle[0].reverse());
    }
''' + old[old.index('    let reverse = needle'):]
source = baseline.replace(old, new)
source = source.replace('                        contains_path(&original, needle),', '                        contains_path_tests::frozen_contains_path(&original, needle),')
source += '\n#[cfg(test)]\nmod contains_path_tests;\n'
(dest / 'lib.rs').write_text(source)
frozen_contains = old.replace('fn contains_path(', 'pub(super) fn frozen_contains_path(', 1)
frozen_fit = extract('fit_abundances').replace('fn fit_abundances(', 'fn frozen_fit_abundances(', 1).replace('contains_path(', 'frozen_contains_path(')
(dest / 'contains_path_tests.rs').write_text('use super::*;\n\n// Frozen beee8d9 oracles keep comparisons independent from optimized code.\n' + frozen_contains + '\n\n' + frozen_fit + '\n\n' + (here / 'tests/test_body.rs').read_text())

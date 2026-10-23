#!/usr/bin/env python3
"""Derive load-aware CPU/instruction checks from the recorded micro raw data."""
import json
import re
import statistics
from pathlib import Path

out = Path(__file__).resolve().parent
rows = json.loads((out / 'reader-raw.json').read_text())
analysis = {
    'hardware': {'cpu': 'Apple M2 Max', 'logical_cpus': 12, 'physical_memory_bytes': 68719476736},
    'hardware_command': 'sysctl -n machdep.cpu.brand_string hw.memsize hw.logicalcpu',
    'loadavg_1m_min': min(row['loadavg'][0] for row in rows),
    'loadavg_1m_max': max(row['loadavg'][0] for row in rows),
}
for mode in ['gzip', 'plain']:
    result = {}
    for name in ['baseline', 'candidate']:
        selected = [r for r in rows if r['mode'] == mode and r['name'] == name and not r['warmup']]
        instructions = [int(re.search(r'(\d+)\s+instructions retired', r['stderr'])[1]) for r in selected]
        result[name] = {'cpu_min_s': min(r['cpu_s'] for r in selected),
                        'cpu_max_s': max(r['cpu_s'] for r in selected),
                        'instructions_median': statistics.median(instructions)}
    result['instructions_reduction_percent'] = 100 * (
        1 - result['candidate']['instructions_median'] / result['baseline']['instructions_median'])
    analysis[mode] = result
(out / 'analysis.json').write_text(json.dumps(analysis, indent=2) + '\n')
print(json.dumps(analysis, indent=2))

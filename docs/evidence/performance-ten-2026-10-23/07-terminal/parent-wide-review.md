# Parent wide-k follow-up

Ran the standalone candidate against the same beee8d9 release baseline on fixed real-RNA 100k pairs with --balanced -k 63, eight threads, one warmup + three alternating measured pairs. Own builds/runs remained serialized; the lock yielded only between complete A/B pairs.

All eight output hash sets and all 177 non-timing report values matched. CPU median was 1.08% lower and wall median 0.61% higher; neither is a certified global speedup or regression. RSS median was 4.54% higher, but the wide representation has unchanged Vec capacities and the observed whole-process RSS range is noisy. Do not infer a memory improvement for wide k. Narrow-key logical capacity savings and matching output behavior support integration, with wide CPU uncertainty retained. Exact per-run values, commands, hashes, reports and host load are in ab100k-k63/raw.json.

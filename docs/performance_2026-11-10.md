# v2 performance experiments, 2026-11-10–11

Version 0.3.6 includes 17 measured, output-preserving improvements on top of
`898b412c`. The last implementation commit is `5819f65`.
[Measurement records](evidence/performance-2026-11-10/measurements.json) retain
input and binary hashes, commands, individual runs, medians, and exact-output
checks. The working experiment directory remains local under
`work/perf-20261110/`; unadopted prototypes are not included in the pushed source.

## Adopted changes

| Area | Changes |
|---|---|
| Counting | Release initial low-k counts after building their exact index; retain only retry-eligible keys; overlap bounded low-k counting with the initial input scan; use seven-byte private low-k observations; choose 256 balanced buckets for large eligible input files. |
| Terminal evidence | Scan both paired ends together; collect ordinary evidence with one canonical scan; parallelize paired and ordinary scans with bounded workers and deterministic reduction. |
| Graph | Derive incoming masks from reciprocal arcs; filter slot probes with exact-key-checked tags; retain tags above 24-bit IDs; share successor encoding; store unitig adjacency in flat arrays; retain unaffected arcs during inferred-tip pruning; pack the parallel outgoing masks into one byte per node. |
| Inference | Remove ineligible flow paths before ranking the remaining candidates. |

The bucket policy selects 256 only when regular input files total at least
64 MiB on disk and the Unix soft open-file limit permits at least 576 file
descriptors. It otherwise keeps 64. Custom bucket counts are unchanged. The split
key remains the hash of the complete canonical k-mer. Kept observation files
retain their existing format. Exact gap resolution remains opt-in and off by
default.

## Measurements and limits

Tests used an Apple M2 Max, arm64, Rust 1.94.0, usually eight workers, and the
same fixed DRR016127 one-million-pair input or an independently downloaded
three-million-pair prefix. Timed panels used one warmup and three alternating
measured pairs. One-thread and file-limit panels were correctness and gross
resource guards with fewer repeats.

| Comparison | Scope | Before → after |
|---|---|---|
| Stock → first 10 changes (`1ac9c68d`), fixed 1M | Whole-process CPU | 301.00 → 266.48 s (−11.5%) |
| Same intermediate comparison | Peak RSS | 1544.00 → 1289.75 MiB (−16.5%) |
| Same intermediate comparison | Raw temporary observations | 4,927,873,840 → 4,611,881,584 bytes (−6.4%) |
| Size-aware 64 → 256 buckets, fixed 1M | Whole-process CPU | 254.81 → 245.86 s (−3.5%; all three pairs lower) |
| Same bucket comparison | Peak RSS | 1252.92 → 1038.17 MiB (−17.1%; all three pairs lower) |
| Same bucket comparison | Elapsed time under heavy external load | 118.20 → 147.05 s; mixed paired direction, no wall-speed improvement established |
| Flat adjacency, frozen real 3M k27 spectrum | Graph-process peak RSS | 993.16 → 908.42 MiB |
| Retain unaffected arcs, same frozen graph | Pruning stage | 3.751 → 1.253 s; graph-process CPU 30.12 → 16.96 s |
| Pack outgoing masks, same frozen graph | Graph-process peak RSS | 734.83 → 717.03 MiB; all three pairs lower |

These comparisons have different baselines and scopes. Their gains must not be
added together. There is no final-17 cumulative elapsed-time claim. Some early
panels began on a quieter host but experienced later load spikes; later host
load averages often exceeded 300. The records retain these conditions. CPU is
user plus system time; peak RSS and Darwin's peak physical footprint are
different metrics. Graph-process memory measurements are not whole-assembly
memory claims.

Increasing bucket counts reduced spill work but did not establish a lower
workspace disk peak: a separate fixed1M trace measured approximately
2391 → 2513 MiB allocated. The largest bucket fell from approximately
2.59 million to 0.69 million observations. This disk trace was separate from
the timing panel. Removing completed observation files earlier did not
reliably reduce the overall peak and was held.

## Correctness and rejected candidates

Accepted changes were checked with hashes of all seven assembly outputs and
stable report fields, allowing only the explicitly intended bucket count or
raw-temporary-byte metadata changes. The final implementation reproduced the
first-ten-change baseline's seven files and 176 non-time fields exactly on
three million pairs;
the only permitted difference was the earlier 64 → 256 bucket policy.
The final transcript SHA-256 was
`c6ac61f1d513bbf0ceab85fbae48eb0ae592a2ac5f330ccd6e9bf15628f841a9`.
This replay was a correctness check, not a matched performance measurement.

Frozen-graph comparisons also checked the full outgoing/incoming-mask digest
before pruning and retained nodes, masks, tip counts, and removals afterward.
The balanced policy was checked through both CLI frontends, with one worker,
and with a restricted file-descriptor limit falling back to 64.

Output-changing trials were eligible for adoption only without degrading the
established recall and misjoining proxies. None was adopted. Examples held or
rejected include sparse recounting that lost expressed reference transcripts,
a shorter bridge-hop limit that lost a transcript and added split-chimera
candidates, and more aggressive weak-tip pruning that lost ATCG00490.1.
Split-chimera candidates and unannotated junction counts are screening proxies,
not confirmed biological errors. The blocked correction filter retained a CPU
benefit but had inconsistent or higher whole-process memory on some inputs;
reversible observation quotients saved disk but regressed on the independent
human varied-quality panel. These remain experimental.

The final implementation passed formatting, 819 Rust workspace/all-target tests,
and the locked release build. The publication record
[`publish-0.3.6.json`](evidence/performance-2026-11-10/publish-0.3.6.json)
records the fixed remote base and final delivery checks.

## Related work

The experiments drew on [Cuttlefish 2](https://doi.org/10.1186/s13059-022-02743-6)
and [GGCAT](https://genome.cshlp.org/content/33/7/1198) for compact graph
representations; [Swiss Tables](https://abseil.io/about/design/swisstables) for
tag-filtered exact lookups; [KMC3](https://doi.org/10.1093/bioinformatics/btx304)
for external counting; and
[Squeakr](https://doi.org/10.1093/bioinformatics/btx636) and
[cache-efficient Bloom filters](https://publikationen.bibliothek.kit.edu/1000025357)
for the held quotient and negative-filter experiments. These are inspirations,
not claims that mintx implements the same complete algorithms.

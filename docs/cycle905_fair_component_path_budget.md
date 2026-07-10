# Cycle905: fair component-spanning path budget

Cycle902's Arabidopsis candidate generator stopped after the first 250,000
completed paths. A single branch-heavy prefix of the large `MinTx_c0`
component consumed the entire budget, so later productive path starts were
never explored. Raising the cap to one million proved that the existing graph
already contained a Trinity-level 90% candidate upper bound.

## Implementation

Component-spanning path collection keeps its existing fast first pass. If that
pass reaches the configured cap, MinTx now:

1. identifies oriented start states with at least one outgoing overlap edge;
2. divides the same configured completed-path budget across those productive
   starts using deterministic floor-and-remainder quotas;
3. reruns path collection with a local cap for each start; and
4. keeps the existing canonical sequence deduplication and final ordering.

The second pass may inspect fewer paths than the cap when some starts exhaust
their local search early. It deliberately does not transfer all unused quota
back to early combinatorial starts, because preventing that monopoly is the
purpose of the rebalance.

Bridge representatives are also deterministic now. MinTx first materializes
the per-endpoint-pair candidates, totally orders them by evidence, sequence,
and endpoint states, and only then performs canonical sequence deduplication.
Previously, deduplicating while iterating a `HashMap` could retain different
provenance-equivalent bridge orientations across processes.

Stitch summaries add:

- `component_spanning_productive_starts`
- `component_spanning_path_cap_rebalanced`

## Arabidopsis candidate upper bound

All rows use the locked degraded Arabidopsis seed1 reads and truth. Candidate
rows are diagnostic pools, not final assemblies.

| Cycle | output | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 905 | fair 250k candidate pool | 713 | 0.020 | 0.460 | 0.824956 | 0.443 | 0.991053 | 2.07 | 60,006,400 |
| 902 | prefix-first 250k candidate pool | 224 | 0.000 | 0.280 | 0.663245 | 0.406 | 0.992252 | 1.73 | 59,789,312 |
| 905 | prefix-first 1M oracle pool | 771 | 0.020 | 0.460 | 0.824956 | 0.484 | 0.991053 | 4.26 | 59,899,904 |
| 899 | Trinity final | 52 | 0.060 | 0.460 | 0.546373 | 0.346 | 0.997440 | - | - |
| 904 | MinTx default final | 87 | 0.000 | 0.180 | 0.537319 | 0.149 | 1.000000 | - | - |

The fair run starts from 768 productive oriented states. Its first pass reaches
250,000, triggers rebalance, and the quota pass completes 59,213 paths. It
recovers the same principal metrics as the one-million-path oracle in about
half the time. The candidate pool now reaches Trinity's 90% recall and exceeds
its mean one-record coverage, but remains two exact transcripts below Trinity
and is intentionally too noisy and inflated to publish as final output.

## Selector audit

The Cycle903 long-read selector cannot be reused unchanged. Applying it at 100
bp filters 81 of 98 incumbents and 678 of 713 candidates; final 90% recall
falls to zero. Degraded data need an additive selector with lower-support
evidence, not the long-read replacement gates.

Truth-free offline sweeps retained all 98 incumbents and ranked candidates by
source group and exact read-pair support. A broad per-group-10 selection reaches
`exact/90%/mean = 0.020/0.460/0.785` with 287 records, chimeric rate `0.202`,
and k-mer precision `0.995`. Requiring proper 180-340 bp mate spans reduces
this to 254 records at `0.020/0.460/0.785`, but still leaves too much record
inflation and requires an expensive post-generation read remap. Neither
selector is enabled or committed as product behavior.

The audit shows that candidate generation is now sufficient for 90% recovery,
while exact recovery and compact candidate selection remain separate gaps.
Cycle906 should score branch transitions during generation with ordered mate
phase evidence, rather than trying to classify hundreds of completed paths
afterward.

## Regression and verification

- Three release Arabidopsis runs emit byte-identical candidate and final
  FASTAs.
- The 150 bp path search does not hit the cap (`4,488` completed paths), so
  rebalance stays off and the Cycle903 final FASTA is byte-identical.
- The standard 100 bp input does not activate component-spanning generation
  and its Cycle903 final FASTA is byte-identical.
- Summary header and value rows both contain 99 fields.
- All 357 Rust tests pass, including a local-quota starvation regression.
- Six continuous-full evaluator tests pass.

## Decision

Cycle905 commits the fair path budget and deterministic bridge selection as a
candidate-generation improvement. Default 100 bp output remains unchanged.
This is real progress toward the target, but not target completion: the final
Arabidopsis exact and 90% metrics still trail the newly demonstrated candidate
upper bound.

# Cycle852 terminal-anchor pair bridge diagnostic

## Objective

Move the Cycle851 pair-bridge diagnostic closer to graph/path-compatible
evidence. The previous diagnostic allowed a read to anchor anywhere inside two
records, which can over-count isoform-shared internal sequence. This cycle adds
an endpoint-anchor option so record-pair bridges can be restricted to read
k-mers drawn from record termini.

This is a truth-free approximation of the conservative graph/path rule used by
transcript graph assemblers: bridge evidence is more credible when it connects
path endpoints rather than arbitrary internal shared exons.

## Implementation

Updated `bench/summarize_record_pair_read_bridges.py`.

New option:

```text
--terminal-anchor-bases N
```

When `N > 0`, a read can still be assigned to a record by all record k-mers, but
the pair-bridge search only uses read positions whose k-mers are present in the
first or last `N` bases of that record. The per-gene output records the active
`terminal_anchor_bases` value.

The implementation remains benchmark-only and does not change MinTx assembly
output.

## Verification

```text
python3 -m unittest bench.test_summarize_record_pair_read_bridges
python3 -m py_compile bench/summarize_record_pair_read_bridges.py bench/test_summarize_record_pair_read_bridges.py
```

Both passed. A new unit test checks that internal-only pair anchors are rejected
when terminal anchoring is required.

## Cycle-numbered comparison

Best F1 rows on the bridge-need target panel:

| cycle | dataset | proxy / setting | selected genes | target genes selected / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|---:|
| 846 | seed773+seed7 combined | max_record_bases <= 266 | 5 | 5 / 6 | 1.000 | 0.833 | 0.909 |
| 850 | seed773 | compact_pair_bridge_score top7 | 7 | 4 / 4 | 0.571 | 1.000 | 0.727 |
| 851 | seed773 | max_anchored_records=3, min_pair_support=3 | 6 | 4 / 4 | 0.667 | 1.000 | 0.800 |
| 852 | seed773 | terminal_anchor_bases=40, max_anchored_records=3, min_pair_support=3 | 6 | 4 / 4 | 0.667 | 1.000 | 0.800 |
| 852 | seed773 | terminal_anchor_bases=25, max_anchored_records=3, min_pair_support=3 | 4 | 3 / 4 | 0.750 | 0.750 | 0.750 |
| 851 | seed7 | max_anchored_records=3, min_pair_support=3 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |
| 852 | seed7 | terminal_anchor_bases=25/40/60/80, max_anchored_records=3, min_pair_support=3 | 2 | 2 / 2 | 1.000 | 1.000 | 1.000 |

## Interpretation

Terminal anchoring strongly reduces the number of observed pair bridges and
keeps the clean seed7 result. On seed773, however, it does not improve the best
recall-preserving F1 beyond Cycle851. A narrow terminal window (`25` or `60`
bases) raises precision to `0.750`, but loses one true bridge-need gene and
therefore drops recall to `0.750`.

This should not be promoted as a default bridge target selector yet. The useful
lesson is that endpoint anchoring is a good precision-mode feature, but safe
partial-to-full recovery still needs a richer graph-compatible candidate source
than terminal k-mer proximity alone. The next cycle should use actual MinTx
component evidence when available, such as path headers, bridge/support tags, or
component candidate tables, rather than approximating graph compatibility from
FASTA sequences only.

# Cycle858 terminal-deficit read support diagnostic

## Objective

Follow up on Cycle857's target-class split. The Cycle854 pair-bridge selector
misses all `terminal_extend` targets, so this cycle measures whether those
targets have direct read-terminal extension support on their missing sides.

## Implementation

Added `bench/summarize_near_below_terminal_support.py`.

The diagnostic reads the Cycle856 near-below case summary, filters
`recommended_action=terminal_extend`, and for each missing transcript side:

- parses left/right terminal missing k-mers;
- uses `near_target_contributing_records` as source record candidates;
- tries the longest contributing records first;
- reuses `bench.probe_partial_terminal_extensions.terminal_support`;
- reports best read support, support margin, extension length, and gap-closed
  fraction per target transcript side.

Added `bench/test_summarize_near_below_terminal_support.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_near_below_terminal_support
python3 -m py_compile bench/summarize_near_below_terminal_support.py bench/test_summarize_near_below_terminal_support.py
```

Both passed.

## Cycle-numbered comparison

The diagnostic was run on the Cycle856 positive panel with:

```text
--min-anchor 35 --max-overlap 140 --max-extension-bases 160 --max-candidate-records 3
```

Outputs:

```text
work/cycle858_terminal_deficit_support/cycle856_terminal_support.tsv
work/cycle858_terminal_deficit_support/cycle856_terminal_support.summary.tsv
```

Selector/target coverage context:

| cycle | panel | selector / diagnostic | target genes recovered / total | target sides supported / total | target sides gap-closed / total |
|---:|---|---|---:|---:|---:|
| 856 | Cycle809 conservative 24-run positive panel | observed_bridge_pairs >= 7, terminal targets only | 0 / 5 | n/a | n/a |
| 857 | Cycle809 conservative target geometry | terminal_extend class | 0 / 5 by pair selector | n/a | n/a |
| 858 | Cycle809 conservative terminal_extend targets | read-terminal support, top 3 contributing records | 5 / 5 supported | 18 / 18 | 1 / 18 |

Terminal support summary:

| cycle | group | target sides | supported sides | gap-closed sides | target genes | supported genes | gap-closed genes | mean gap kmers | mean support | mean extension bases | mean gap-closed fraction |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 858 | all | 18 | 18 | 1 | 5 | 5 | 1 | 47.2 | 82.8 | 19.9 | 0.409 |
| 858 | left | 9 | 9 | 0 | 5 | 5 | 0 | 27.0 | 44.2 | 32.1 | 0.653 |
| 858 | right | 9 | 9 | 1 | 5 | 5 | 1 | 67.4 | 121.3 | 7.8 | 0.164 |

Representative rows:

| cycle | dataset | output gene | transcript | side | gap kmers | best support | extension bases | gap-closed fraction | status |
|---:|---|---|---|---|---:|---:|---:|---:|---|
| 858 | main_degraded_s6_seed23 | MinTx_c4_g1 | g3_i1 | left | 26 | 1 | 47 | 0.940 | supported |
| 858 | main_degraded_s6_seed23 | MinTx_c4_g1 | g3_i1 | right | 67 | 97 | 7 | 0.077 | supported |
| 858 | main_degraded_s6_seed7 | MinTx_c5_g1 | g5_i1 | right | 102 | 204 | 1 | 0.008 | supported |
| 858 | val_skew64_s6_seed17 | MinTx_c5_g1 | g6_i1 | right | 1 | 102 | 26 | 1.000 | gap_closed |

## Interpretation

The terminal targets are not unsupported. All five terminal-extend target genes
have at least one read-supported extension on every missing side inspected.
That means Cycle857's terminal failure is not because the reads lack terminal
evidence; it is because the current pair-bridge selector is looking at the
wrong signal.

However, direct terminal extension alone is not enough to recover most of these
targets to full. Only `1 / 18` target transcript sides fully closes the inferred
gap under this diagnostic. Several large right-side gaps have high read support
but only a very short extension, suggesting that the available read evidence
anchors at a terminal edge without spanning the whole missing interval.

The next implementation should therefore treat terminal deficits as a
two-stage problem:

1. use terminal read support to choose the side and source record;
2. then bridge or chain through additional read/path evidence until the
   measured left/right coverage-hit gap is actually reduced.

This mirrors the broader assembler lesson: terminal recovery is not just
"append the next read tail"; for low-expression isoforms it often needs a
mate/path-guided terminal chain, with the coverage-hit gap used as the stopping
criterion.

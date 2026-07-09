# Cycle857 selector failure geometry

## Objective

Use the Cycle856 positive panel to explain why the Cycle854 pair-count selector
does not generalize. The goal is to separate target classes by their actual
coverage-gap geometry before adding another selector or materializer.

## Implementation

Added `bench/summarize_selector_failure_geometry.py`.

The diagnostic joins:

- `work/cycle856_positive_case_scan/cycle809_conservative_near_below_summary.tsv`
- `work/cycle856_positive_case_scan/cycle809_conservative.term40.panel.tsv`
- each per-run `near_below_targets.tsv`

It emits one row per near-below target gene with:

- recommended action from the coverage-hit target summarizer
- internal and terminal missing k-mer sizes
- covered-run fragmentation
- main internal missing span size
- contributing-record count
- Cycle854 fixed-rule hit/miss flags

Added `bench/test_summarize_selector_failure_geometry.py`.

## Verification

```text
python3 -m unittest bench.test_summarize_selector_failure_geometry
python3 -m py_compile bench/summarize_selector_failure_geometry.py bench/test_summarize_selector_failure_geometry.py
```

Both passed.

## Cycle-numbered comparison

Cycle856 showed the fixed Cycle854 rules fail on the broader positive panel.
Cycle857 explains which targets they miss.

| cycle | panel | selector | selected target genes / total | precision | recall | F1 |
|---:|---|---|---:|---:|---:|---:|
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 | 6 / 6 | 0.857 | 1.000 | 0.923 |
| 854 | seed773+seed7 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 6 / 6 | 1.000 | 1.000 | 1.000 |
| 856 | Cycle809 conservative 24-run positive panel | observed_bridge_pairs >= 7 | 7 / 23 | 0.089 | 0.304 | 0.137 |
| 856 | Cycle809 conservative 24-run positive panel | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 3 / 23 | 0.115 | 0.130 | 0.122 |
| 857 | Cycle809 conservative target geometry | observed_bridge_pairs >= 7, internal targets only | 7 / 18 | n/a | 0.389 | n/a |
| 857 | Cycle809 conservative target geometry | observed_bridge_pairs >= 7, terminal targets only | 0 / 5 | n/a | 0.000 | n/a |

Action-class breakdown:

| cycle | selector | internal_bridge_or_patch hit / total | terminal_extend hit / total |
|---:|---|---:|---:|
| 857 | observed_bridge_pairs >= 7 | 7 / 18 | 0 / 5 |
| 857 | observed_bridge_pairs >= 7 AND max_pair_coverage_ratio >= 2.82176 | 3 / 18 | 0 / 5 |
| 857 | observed_bridge_pairs >= 7 AND effective_pair_bridge_score >= 1184 | 7 / 18 | 0 / 5 |

Target geometry summary:

| cycle | group | target genes | internal action | terminal action | mean internal missing kmers | mean terminal missing kmers | mean observed bridge pairs |
|---:|---|---:|---:|---:|---:|---:|---:|
| 857 | all targets | 23 | 18 | 5 | 64.0 | 23.7 | 5.35 |
| 857 | observed >= 7 hit | 7 | 7 | 0 | 76.7 | 6.0 | 11.0 |
| 857 | observed >= 7 miss | 16 | 11 | 5 | 58.5 | 31.5 | 2.88 |

## Interpretation

Cycle857 shows that the Cycle854 failure is not just a bad threshold. It is a
target-class mismatch.

The terminal-extension class is invisible to the current pair-bridge selector:
all five `terminal_extend` targets have `observed_bridge_pairs < 7`, and the
coverage-ratio/effective-score variants also recover zero of them. These need a
terminal extension/materialization path driven by missing left/right k-mers and
terminal read support, not a record-pair bridge-count rule.

The internal class is only partly covered: `observed_bridge_pairs >= 7` recovers
7 of 18 internal targets. The missed internal targets still have large missing
spans, with examples up to `105` main internal kmers, but their terminal-anchored
pair evidence is weak. Those cases need span-specific evidence: whether reads
or paths cover the particular missing internal interval, not whether a gene has
many generic record-pair bridges.

The next implementation cycle should split partial-to-full recovery into two
selectors/materializers:

1. terminal deficit: target left/right missing k-mers with terminal read
   extension or mate-supported terminal chains;
2. internal deficit: target the main internal missing span using
   contributing-record layout and span-covering read/path evidence.

This is closer to how graph/path assemblers effectively recover isoforms:
extension and internal path completion are different operations, even when both
show up as partial transcript coverage.

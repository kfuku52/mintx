# Cycle917: terminal-signature compaction

Cycle916 preserved Trinity-level exact and 90% one-record recall while reducing
the six-dataset output from 1,915 to 1,906 records. Cycle917 removes redundant
proper-mate phases that have the same transcript terminals without discarding
the shorter partials needed by degraded or alternative isoforms.

## Junction audit

The first prototype recorded proper-mate coverage at every source-path
junction. On Arabidopsis seed1, 3,364 of 4,329 candidate junctions had at least
one spanning mate, and 377 candidates had every junction supported. Minimum
junction support was not a safe filter:

- three >=90% providers had an unsupported junction;
- one of them was the exact AT4G32100.1 unsupported-prefix completion;
- six other >=90% providers had minimum junction support one.

Fully supported long paths could still append an isoform-incompatible terminal
to a correct contained partial. Junction coverage is therefore useful
diagnostic evidence, but not sufficient to delete a path by itself. The
diagnostic instrumentation was removed before the production implementation so
it does not add mapping time or memory.

## Terminal signatures

The accepted selector groups proper-mate records by:

```text
(output gene-like group, first 25 bases, last 25 bases)
```

Within each group it retains at most three records, ordered by:

1. shorter sequence;
2. higher proper-mate support;
3. original deterministic output order.

Shorter-first ordering is intentional. A longer sequence with the same
terminals can include an internally recombined extension, while a shorter
record can be the longest exact partial of another isoform. Keeping three
records allows internal exon phases to differ even when both transcript ends
are identical.

The implementation sorts a compact `Vec<usize>` of record indices by terminal
signature. It does not clone sequence anchors or gene names. The controls are:

```text
--component-spanning-proper-mate-terminal-signature-anchor-bases 25
--component-spanning-proper-mate-max-paths-per-terminal-signature 3
```

Setting the maximum to zero disables this cycle's compaction.

## Ablation

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | terminal-pair cap | records | exact full | >=90% one-record | mean coverage | chimeric | uncontained | k-mer recall | decision |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 917 | 2 | 1,839 | 11 | 164 | 0.814009 | 179 | 189 | 0.859500 | reject |
| 917 | 3 | 1,872 | 11 | 168 | 0.818279 | 197 | 207 | 0.859680 | accept |
| 917 | 4 | 1,885 | 11 | 168 | 0.818279 | 209 | 219 | 0.859680 | safe, less compact |
| 917 | 5 | 1,889 | 11 | 168 | 0.818279 | 213 | 223 | 0.859680 | safe, less compact |
| 916 | disabled | 1,906 | 11 | 168 | 0.818279 | 230 | 240 | 0.859680 | baseline |

The cap of two loses four 90%-covered transcripts and is not used. Three is the
smallest tested cap that preserves every tracked recall, coverage, and k-mer
metric.

## Tool comparison

| Cycle | tool / variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 917 | MinTx terminal signatures | 1,872 | 0.036667 | 0.560000 | 0.818279 | 197 | 0.105235 | 207 | 0.999314 | 0.859680 |
| 916 | MinTx previous | 1,906 | 0.036667 | 0.560000 | 0.818279 | 230 | 0.120672 | 240 | 0.999314 | 0.859680 |
| 917 | Trinity reference | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle917 removes 34 records, of which 33 are chimeric and uncontained under
the simulator truth. The chimeric rate decreases from 0.120672 to 0.105235.
The output still contains 309 gene-like groups, or 6.06 records per group,
versus Trinity's 251 gene groups and 1.27 records per group. The group-count
gap is 1.23-fold, but the total output remains 5.85 times Trinity's, so the
320-record objective is not yet complete.

| Cycle | dataset | records | exact full | >=90% full | mean coverage | chimeric | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 917 | Arabidopsis seed1 | 301 | 6 | 30 | 0.815600 | 40 | 45 |
| 917 | Arabidopsis seed2 | 304 | 1 | 27 | 0.791577 | 42 | 43 |
| 917 | Arabidopsis seed3 | 300 | 3 | 27 | 0.806709 | 42 | 46 |
| 917 | yeast seed1 | 305 | 1 | 30 | 0.842296 | 23 | 23 |
| 917 | yeast seed2 | 343 | 0 | 26 | 0.824380 | 31 | 31 |
| 917 | yeast seed3 | 319 | 0 | 28 | 0.829115 | 19 | 19 |

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 preserve 11/200 exact, 22/200 at 90%,
and mean coverage 0.248588. Records decrease from 332 to 321, chimeric records
from 103 to 94, and uncontained records from 130 to 119.

Five interleaved Arabidopsis seed1 runs with the final release binary give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 917 | terminal cap 3 | 4.18 | 72,138,752 | `1cd36cc656b976fe3be4e5b60ececc068ba09d04502d1659e224817c0fddaad4` |
| 917 | same binary, cap disabled | 4.13 | 75,870,208 | `bae43cb50bae4ff6c874954c8652586e152ee69487ec5c83feb19e4da5a1c0ba` |

The 0.05-second difference is within run variation. The sorted-index
implementation does not increase peak RSS in this A/B and uses no persistent
sequence-key map.

## Verification

- all 362 Rust tests pass, including terminal-signature ordering and capping;
- `cargo fmt --check` and `git diff --check` pass;
- five enabled and five disabled resource outputs are deterministic;
- the final release binary reproduces all five remaining panel FASTAs and all
  four holdout FASTAs byte-for-byte;
- all six panel and four holdout metric comparisons preserve exact, 90%, mean
  coverage, and k-mer metrics.

## Decision

Promote the three-path terminal-signature cap as the Cycle917 default. It is a
larger quality-neutral compaction step than Cycle916, but the main cardinality
gap remains.

The next cycle should partition records sharing one terminal pair by internal
branch signature. A candidate can be represented by the ordered source-member
or junction-k-mer choices that differ from the group's consensus. Selecting one
record per supported internal phase, rather than three records per terminal
pair, is the next route toward Trinity-like cardinality without repeating the
unsafe global k-mer set-cover result.

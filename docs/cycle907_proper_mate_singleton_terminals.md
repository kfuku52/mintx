# Cycle907: proper-mate selection and singleton terminal completion

Cycle906 established a Trinity-level candidate upper bound for degraded
Arabidopsis 90% recovery, but its raw-facing read-unitig graph still had only
one exact full transcript and no compact selector. Cycle907 orients standard
inward-facing right mates into transcript direction, ranks completed paths by
proper-mate support, and closes bounded low-count terminal gaps.

## Implementation

`mintx stitch --component-spanning-proper-mate-selection` rescans paired
reads after candidate generation. It uses a sparse exact-match index with one
candidate marker every 16 bases, verifies the complete read sequence, and
counts a pair only when left and reverse-complemented right mappings occur in
order with a start-to-start span of 180 to 340 bases. Supported candidates are
assigned to the source gene-like group and at most ten are added per group.

`--component-spanning-read-unitigs` now counts left reads forward and right
reads in reverse-complement orientation for standard inward-facing paired-end
input. This combines support from both mates in one directed graph without
materializing reverse-complement read strings.

`--component-spanning-singleton-terminal-walk` then extends each diagnostic
candidate through the directed read graph. The walk:

- follows only a unique count-two-or-higher predecessor or successor;
- may cross at most four count-one edges when exactly one path reaches a solid
  node or a graph dead end;
- stops at every solid branch, singleton ambiguity, or cycle; and
- adds at most 400 bases per side.

The singleton rule targets degraded 5-prime boundaries without lowering the
whole graph to count one. Extended candidates are canonical-sequence
deduplicated before proper-mate scoring.

All three features are explicit. Normal `mintx assemble` and `mintx stitch`
output remain unchanged.

## Trinity comparison

All rows use the locked degraded Arabidopsis seed1 truth, 10,000 standard
inward-facing read pairs, and the ordinary m4 source. Candidate rows are upper
bounds; selected rows are final FASTA outputs.

| Cycle | tool / output | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 907 | MinTx singleton + proper-mate selected | 313 | 0.060 | 0.580 | 0.772518 | 0.160 | 1.000000 | 4.39 | 71,446,528 |
| 907 | MinTx oriented candidate upper bound | 792 | 0.060 | 0.580 | 0.847141 | 0.532 | 1.000000 | - | - |
| 907 | MinTx oriented, no singleton walk | 341 | 0.000 | 0.500 | 0.743094 | 0.147 | 1.000000 | - | - |
| 906 | MinTx raw-facing candidate upper bound | 1,166 | 0.020 | 0.500 | 0.836255 | 0.382 | 1.000000 | 2.71 | 72,261,632 |
| 899 | Trinity final | 52 | 0.060 | 0.460 | 0.546373 | 0.346 | 0.997440 | - | - |
| 905 | MinTx default final | 87 | 0.000 | 0.180 | 0.537319 | 0.149 | 1.000000 | - | - |

The selected Cycle907 output matches Trinity's exact recall, exceeds its 90%
recall by six of 50 transcripts, and exceeds mean best coverage by 0.226. Its
chimeric rate is less than half Trinity's while preserving k-mer precision
1.0. It remains much less compact than Trinity: 313 versus 52 records.

The exact sets are not identical. Trinity contains AT2G43120.1, AT4G03450.2,
and AT5G07360.2. Cycle907 contains AT2G43120.1 plus AT3G48330.1 and
AT3G48330.2. The comparison is therefore metric-level parity, not recovery of
the same transcripts.

## Terminal diagnosis

Before singleton completion, the three Trinity-exact transcripts had best
MinTx candidate 5-prime gaps of 63, 121, and 105 bases. Their true graph paths
contained only short count-one entrances: three, one, and eight edges before
returning to count-two-or-higher sequence. The four-edge production rule
closes AT2G43120.1 and also closes two isoforms of the AT3G48330 graph family.
It does not truth-specifically chase the remaining Trinity records.

## Rejected alternatives

- Reducing read-unitig minimum length from 80 to 25 produced 11,423
  candidates, reduced k-mer precision to 0.953, and still recovered no exact
  transcript. A 40-base minimum reached 0.54 at 90% but reduced precision to
  0.975. The 80-base minimum remains safer.
- Greedy marginal k-mer novelty compressed output to 127 records but reduced
  90% recall to 0.36 because alternative isoform phases can share the same
  k-mer set.
- Residual proper-pair-ID selection improved the three-path operating point
  slightly but reduced the ten-path 90% recall from 0.46 to 0.44.
- Raising minimum proper-mate support to 50 preserved 90% recall but removed
  the low-expression exact candidate. Low support must be handled by bounded
  graph topology rather than a global threshold.
- Unrestricted unique count-one terminal walking was not used. The committed
  rule requires a bounded unique bridge to a solid node or dead end.

## Verification

- Three release runs emit byte-identical candidate and final FASTAs.
- Release resource medians are 4.39 seconds and 71,446,528 bytes peak RSS.
- With all new options off, the standard default FASTA is byte-identical to
  Cycle906.
- Release and debug explicit-mode FASTAs are byte-identical.
- Summary header and value rows both contain 117 fields.
- All 359 Rust tests and six continuous-full evaluator tests pass.
- `cargo fmt --check` and `git diff --check` pass.

## Decision

Cycle907 commits these features as an explicit operating point. It reaches the
three requested Trinity metrics on Arabidopsis seed1, but is not promoted to
the default yet because record inflation is 6.26 and cross-seed/species
generalization has not been measured. Cycle908 should rerun Arabidopsis and
yeast seeds 2/3, then add phase-aware compaction without losing the exact
singleton closures.

# Cycle906: read-graph unitig candidates

Cycle905 showed that a count-two source graph contains enough sequence for
Trinity-level degraded Arabidopsis 90% recovery, while the normal count-four
source graph remains one transcript short. Replacing the count-four graph with
count two is not safe: it improves all three Arabidopsis seeds but reduces 90%
recall on two of three yeast seeds. Cycle906 therefore keeps count-four
incumbents and adds count-two graph material only to an explicit candidate
surface.

## Implementation

`mintx stitch --component-spanning-read-unitigs` now performs a second,
directed k-mer count during the existing read scan. The option:

- requires `--component-spanning-candidates-out`;
- retains the existing canonical count map for low-count bridge walks;
- sends the directed count map through the same compacted de Bruijn unitig
  implementation used by `mintx assemble`;
- keeps unitigs of at least 80 bases by default;
- assigns each read unitig to a source component by canonical-kmer voting; and
- adds those unitigs to the bounded, fair component-spanning path graph.

The unitig builder is shared rather than copied, so graph compaction semantics
remain identical between assembly and diagnostic stitching. The minimum can be
changed with `--component-spanning-read-unitig-min-len`.

The extra directed map and graph are allocated only when the explicit option
is enabled. Normal `assemble` and `stitch` behavior remains unchanged.

Stitch summaries add:

- `component_spanning_read_unitigs_enabled`
- `component_spanning_read_unitig_min_len`
- `component_spanning_read_unitigs`

## Arabidopsis candidate comparison

All rows use the locked degraded Arabidopsis seed1 reads and the ordinary m4
source unless noted. Candidate pools are upper-bound diagnostics, not final
assemblies.

| Cycle | output | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | k-mer precision | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 906 | m4 source + m2 read unitigs | 1,166 | 0.020 | 0.500 | 0.836255 | 0.382 | 1.000000 | 2.71 | 72,261,632 |
| 905 | m4 source only | 636 | 0.000 | 0.440 | 0.793090 | 0.604 | 1.000000 | 2.08 | 52,490,240 |
| 905 | diagnostic m2 source | 713 | 0.020 | 0.460 | 0.824956 | 0.443 | 0.991053 | 2.07 | 60,006,400 |
| 899 | Trinity final | 52 | 0.060 | 0.460 | 0.546373 | 0.346 | 0.997440 | - | - |
| 905 | MinTx default final | 87 | 0.000 | 0.180 | 0.537319 | 0.149 | 1.000000 | - | - |

The integrated graph contributes 176 component-assigned read unitigs. It
raises the m4-source candidate upper bound from 22 to 25 of 50 transcripts at
90%, crossing Trinity by two transcripts, while preserving k-mer precision
1.0. Raising the completed-path cap from 250,000 to one million produces
`1,269` candidates and slightly higher mean coverage (`0.843718`), but exact
and 90% recall stay at `0.020/0.500`. The remaining exact deficit is not path
cap starvation.

The release resource values are medians of three runs. All three 250k FASTAs
are byte-identical.

## Rejected alternatives

### Adaptive m2 replacement

A three-way m2/m4/m8 source threshold was implemented and tested, then
removed. It selected m2 for clean, complex species panels. Arabidopsis seed1
improved from `0.180` to `0.280` at 90%, and seeds2/3 improved from
`0.180/0.160` to `0.240/0.260`. Yeast seed1/2 regressed from `0.360/0.300` to
`0.280/0.220`; seed3 tied at `0.280`. The response is species-dependent, so
m2 cannot replace m4 in the default.

### Read-graph terminal sinks

Long dead-end read-graph walks were also tested as terminal candidates and
removed. On the m2 candidate pool they increased mean coverage and records but
left exact/90% unchanged at `0.020/0.460`, while reducing k-mer precision from
`0.991` to `0.979`. The missing path is internal, not a terminal-only gap.

## Regression and verification

- With the option off, standard 100 bp, long 150 bp, and high-error 100 bp
  final FASTAs are byte-identical to Cycles903-905.
- Their summaries contain 102 fields, report the feature disabled, and report
  zero read unitigs.
- Three explicit read-unitig candidate runs are byte-identical.
- All 357 Rust tests pass, including shared unitig-builder and directed versus
  canonical k-mer count checks.
- Six continuous-full evaluator tests pass.
- `cargo fmt --check` and `git diff --check` pass.

## Decision

Cycle906 commits the explicit read-unitig candidate surface. It establishes a
truth-free m4-preserving candidate upper bound above Trinity for degraded
Arabidopsis 90% recall and mean coverage. It is not promoted to final output:
the pool is highly inflated, and exact recall remains `0.020` versus Trinity's
`0.060`. Cycle907 should add compact candidate selection with ordered proper
mate-span support, then target the two remaining exact transcripts separately.

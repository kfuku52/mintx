# Cycle 1003: context-resolution audit foundation

Cycle 1003 tests the proposed context-first architecture without replacing any
assembly semantics. It adds three observational instruments:

1. SOTA-gap attribution across primary graph, post-inference candidate, and
   final-selection stages;
2. a branch-context evidence-class (BCEC) quotient audit with an explicit
   replay reservoir; and
3. fine-grained count and graph timers.

The cycle rejects BCEC as a production replacement in its current form and
localizes the measured recovery gap upstream, in primary graph representation.
It therefore changes the next accuracy boundary from global candidate
selection to evidence-guarded local graph recovery.

## Implemented diagnostics

`bench/diagnose_v2_failure_attribution.py` compares MinTx, a designated
comparator, and the post-inference `tier.all.fa` sidecar against one reference
population. With an optional primary GFA, each comparator-only transcript is
classified as:

- absent from the primary graph;
- present as k-mers but disconnected;
- present as a graph path but absent from the candidate sidecar; or
- present in the candidate sidecar but absent from final output.

The output records that the candidate scope is post-inference, the graph scope
is primary only, and biological identifiability is not measured.

`--bcec-audit` / `--v2-bcec-audit` writes an observational TSV. Accepted
fragments are canonicalized by full path, mate anchors, signed endpoints, and
span, then projected at endpoint widths 8, 16, and 32. Every nonaccepted pair
remains in the required replay reservoir. The binned projection preserves
current pair-link anchors but is explicitly **not** lossless for the complete
inference model.

The audit is truth-safe at its file boundary:

- its destination is checked against short- and long-read inputs, assembly,
  report, confidence, GFA, and all derived tier outputs, including aliases;
- it is published by same-directory atomic replacement; and
- its exact-fragment map is consumed and released before inference.

Audit observation, projection/write, and combined times are reported
separately. Observation time is cumulative worker time nested within the
evidence timer; it is not presented as an independent wall-time stage.

The v2 report now separates initial, low-k correction, and primary correction
ingest/finish time, plus accumulated proposal, primary DBG, weak-tip, and
unitig graph time.

## H0: measured SOTA-gap location

The fixed 1M-pair DRR016127 comparison uses expressed TAIR10 transcripts with
TPM >= 1 and rnaSPAdes as the comparator.

| Measure | Count |
|---|---:|
| Expressed population | 19,691 |
| MinTx bi90 | 462 |
| rnaSPAdes bi90 | 610 |
| Intersection | 385 |
| rnaSPAdes-only | 225 |
| MinTx-only | 77 |
| Net gap | 148 |

The 225 rnaSPAdes-only transcripts attribute as follows:

| Stage | Count | Share |
|---|---:|---:|
| Primary graph absent | 177 | 78.7% |
| Primary graph disconnected | 41 | 18.2% |
| Graph path present, candidate absent | 7 | 3.1% |
| Candidate present, final selection absent | 0 | 0.0% |

Thus 218/225 (`96.9%`) of the comparator-only set is blocked at primary graph
representation, not final selection. Geometry is terminal-deficit for 207/225
(`92.0%`), mixed for 15, and overextended/fused for 3.

This is a truth-assisted diagnostic, not proof that all 218 transcripts are
recoverable from the reads. It does, however, reject a selector-first
explanation of the current gap.

## H1: BCEC gate

The corrected audit retains mate anchors in every binned class.

| Input | Pairs | Accepted | Reservoir | Exact classes | BCEC@16 classes | Class ratio | Wire ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| synthetic isoform oracle | 20,000 | 9,858 | 10,142 (50.71%) | 9,727 | 4,011 | 0.4124 | 0.5028 |
| DRR016127 100k | 100,000 | 63,468 | 36,532 (36.53%) | 62,219 | 56,679 | 0.9110 | 1.1487 |
| DRR016127 1M | 1,000,000 | 636,593 | 363,407 (36.34%) | 611,961 | 530,024 | 0.8661 | 1.1046 |

On the synthetic oracle, BCEC@16 merges many accepted fragments, but the
reservoir-inclusive object lower bound is still
`4,011 + 10,142 = 14,153`, or `70.8%` of input pairs.

On real 100k RNA, 61,146/62,219 exact classes (`98.3%`) are singletons. The
anchor-preserving quotient removes only `8.9%` of exact classes, while its
key-and-count wire lower bound is `14.9%` larger than the exact representation.
At 1M, greater coverage improves class merging only to `13.4%`; the wire lower
bound remains `10.5%` larger than exact. The estimate still excludes reservoir
payload, headers, indexes, coverage tables, and allocator overhead, so
including the complete representation can only weaken these results.

The current BCEC design therefore fails the planned compression and semantic
gates. It remains an optional audit and does not replace reads or evidence
classes.

## Performance attribution

The median-total old-binary 100k run has:

| Count substage | Milliseconds |
|---|---:|
| Initial ingest | 1,227 |
| Initial finish | 649 |
| Low-k correction ingest | 11,942 |
| Low-k correction finish | 356 |
| Primary correction ingest | 12,460 |
| Primary correction finish | 272 |
| Other | 32 |
| Count total | 26,938 |

The three ingest stages account for `95.1%` of count time in that run.
Count plus graph is `37,073 / 43,124 = 86.0%` of total time. This makes
correction ingest, rather than bucket finish or the primary DBG constructor,
the next performance boundary.

A first bounded experiment replaced modulo by a mask for the default
power-of-two bucket count. All six 100k A/B outputs retained the known SHA256
`c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`,
but the three-run median regressed:

| Build | Count ms | Total ms |
|---|---:|---:|
| Baseline | 26,938 | 43,124 |
| Candidate | 28,074 | 44,529 |
| Delta | +4.2% | +3.3% |

The candidate was reverted. The next performance experiment targets temporary
allocation in correction scoring and must pass differential output tests before
measurement.

## Meaning preservation

With the truth-safe audit implementation:

- synthetic primary FASTA, all five tier FASTAs, and GFA are byte-identical to
  audit-off output;
- DRR016127 100k primary FASTA retains the known SHA256
  `c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`;
  and
- DRR016127 1M primary FASTA retains the known SHA256
  `bda8a59cb696ad572011694e7ea5771e18e113f6adbb762934dbb4b588c0c7e0`.

Focused Rust tests cover audit partitioning, reverse-complement
canonicalization, anchor preservation, parallel equality, merge guards,
destination aliases, atomic publication, and timing relationships. Focused
Python tests cover failure attribution and runner flag forwarding.

Artifacts:

- `work/phase0-context-audit/synthetic/`
- `work/phase0-context-audit/real100k/`
- `work/phase0-context-audit/real1m/`
- `work/phase0-context-audit/bucket-fastpath-ab/`

## Decision and next boundary

Do not promote BCEC into inference. Do not spend the next accuracy cycle on
global selection: the measured comparator-only gap contains no
candidate-present/selection-absent transcripts.

The next accuracy cycle should resolve only the 218 graph-blocked transcripts.
Before changing production graph construction, it should distinguish
read-absent, sub-threshold, pruned, and low-k-representable terminal deficits.
Any recovery must be local, read-supported, bounded in span, and deferred when
support is ambiguous.

The next performance cycle should optimize correction ingest allocations under
reference-equivalence tests. Neither direction constitutes a new SOTA claim.

The resulting low-k/raw-read boundary probes and promoted correction
optimization are recorded in
[Cycle 1004](cycle1004_local_evidence_boundary.md).

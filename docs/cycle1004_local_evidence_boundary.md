# Cycle 1004: local evidence boundary

Cycle 1004 turns the Cycle 1003 stage attribution into a bounded next
implementation decision. It adds a truth-targeted raw-read surface audit,
exposes the accumulated low-k graph as an optional diagnostic sidecar, and
promotes one semantics-preserving correction hot-path optimization.

The accuracy work in this cycle is observational. It does not add recovered
transcripts or change assembly selection.

## Implemented diagnostics

`mintx-v2-targeted-kmer-audit` accepts a truth FASTA, a failure-attribution
TSV, and paired or unpaired reads. It retains only the named truth
transcripts, constructs deduplicated canonical exact `k` and `k+1` key
indexes, and streams the reads once.

For each target it reports:

- raw-observed and solid `k`-mer window fractions;
- raw-observed and solid exact `k+1` transition fractions;
- the longest contiguous raw and solid path runs; and
- a conservative `raw_read_absent`, `subthreshold`, or `graph_key_ready`
  classification.

A supported `k`-mer starts a run of `k` bases. Each consecutive supported
`k+1` key extends it by one base. An invalid, absent, or below-threshold node
or transition breaks the run. The readiness boundary is inclusive and
defaults to a longest-run fraction of `0.90`.

`graph_key_ready` deliberately does not mean that a production graph path is
connected. It means only that the strict exact raw key-count model has the
required contiguous surface. The audit does not model base qualities,
correction, mate phasing, repeat placement, or biological identifiability.

The standalone audit:

- rejects output aliases against every input and between its two outputs,
  including lexical, parent, symlink, and hardlink aliases;
- publishes each TSV by same-directory atomic replacement; and
- leaves the production assembly configuration and inference path untouched.

The optional `--low-k-gfa` / `--v2-low-k-gfa` sidecar serializes the actual
accumulated low-k unitig graph used by multi-k rescue. It is valid only when
multi-k rescue is enabled and the accumulated low-k spectrum exists. Enabling
the sidecar adds diagnostic serialization I/O but does not alter candidates or
selection.

## Fixed 1M raw-read audit

The audit uses the 225 rnaSPAdes-only, expressed TAIR10 transcripts from Cycle
1003, the fixed one-million-pair DRR016127 sample, and the same `0.90`
full-path boundary as the bi90 attribution.

At primary `k=27` and the production effective minimum count of three:

| Primary attribution stage | Raw path absent | Raw path present, solid path short | Solid key-ready | Total |
|---|---:|---:|---:|---:|
| Graph absent | 101 | 76 | 0 | 177 |
| Graph disconnected | 19 | 22 | 0 | 41 |
| Graph path present, candidate absent | 0 | 2 | 5 | 7 |
| **Total** | **120** | **100** | **5** | **225** |

All 218 primary-graph-blocked targets therefore lack a 90%-length contiguous
solid exact-key path in the uncorrected read surface. This rejects the narrow
explanation that the current primary graph constructor merely failed to
materialize an already complete count-three exact path.

The result is not proof that all 120 `raw_read_absent` targets are biologically
unrecoverable. In this audit the label means that even count-one exact `k` and
`k+1` keys do not form a contiguous 90% aggregate surface. Quality-aware
correction, paired-fragment context, and lower-resolution local reconstruction
remain outside the model.

## Low-k and count-threshold probes

The 218 graph-blocked targets were re-audited at primary and accumulated low-k
values, using count thresholds three and two:

| Probe | Raw path absent | Subthreshold | Solid key-ready |
|---|---:|---:|---:|
| `k=27`, count >= 3 | 120 | 98 | 0 |
| `k=23`, count >= 3 | 106 | 112 | 0 |
| `k=27`, count >= 2 | 120 | 97 | 1 |
| `k=23`, count >= 2 | 106 | 111 | 1 |

Lowering `k` from 27 to 23 moves 14 targets from raw-path-absent to
subthreshold, but produces no new count-three key-ready target. Lowering the
count boundary to two makes only one graph-blocked target key-ready.

The accumulated low-k GFA agrees with this result:

| Primary graph state | Accumulated low-k absent | Accumulated low-k disconnected | Accumulated low-k full path |
|---|---:|---:|---:|
| Graph absent | 162 | 15 | 0 |
| Graph disconnected | 0 | 41 | 0 |

Across all 225 comparator-only targets, the low-k graph increases mean k-mer
fraction by `0.00726`, mean transition fraction by `0.00723`, and mean longest
path fraction by only `0.00096`. Existing global low-k rescue does not recover
a full path in this target set.

These observations reject two broad next steps:

1. globally replacing the primary graph with the existing smaller `k`; and
2. globally lowering the solid-count boundary.

The remaining accuracy hypothesis is narrower: retrieve reads around observed
weak intervals, preserve their unique flanking anchors, and use correction,
proper-pair support, and competing-path checks to construct a bounded local
patch. Targets without an evidence-supported unique patch must remain
unresolved.

## Correction hot-path promotion

Cycle 1003 localized most count time to correction ingest. The promoted
optimization:

- reuses the coverage-difference vector as cumulative coverage;
- replaces a three-element per-position allocation with a fixed array; and
- replaces left/right anchor arrays with one forward scan.

An exact current-source A/B built the baseline from the same source tree while
replacing only `mintx-kmer` with its pre-optimization implementation. Three
paired 100k runs produced:

| Metric | Baseline median ms | Candidate median ms | Delta |
|---|---:|---:|---:|
| Count total | 27,794 | 25,024 | -10.0% |
| Low-k correction ingest | 12,254 | 11,791 | -3.8% |
| Primary correction ingest | 13,005 | 10,808 | -16.9% |
| Pipeline total | 44,112 | 40,967 | -7.1% |

All six assemblies retained SHA256
`c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`.
Differential tests compare the optimized functions with copies of the prior
implementations across multiple `k` values, ambiguous bases, ties, parameter
variants, and weak-run boundaries.

Median peak RSS was 603,332,608 bytes for the baseline and 613,351,424 bytes
for the candidate. That noisy `+1.7%` observation is not evidence of a memory
improvement, so this cycle claims only the measured time reduction.

## Decision and next gate

Promote the correction hot-path change. Keep BCEC observational and keep the
targeted read audit outside production inference.

The next accuracy implementation must start from an assembly-native
counterexample or weak interval, not a truth transcript. Its minimum viable
path is:

1. emit bounded primary-graph weak intervals with unique left and right
   anchors;
2. build region-to-read postings while reads are already streamed;
3. reconstruct only the requested interval from retained raw/corrected reads;
4. require proper-pair support, exact flank agreement, bounded span, and no
   equally supported competing patch; and
5. publish unresolved ambiguity when the gate cannot certify one patch.

Before promotion, the local backend must be tested on a truth-known synthetic
panel against one-k and full global multi-k baselines. It must preserve output
identity when disabled, avoid chimera regressions, and demonstrate that the
refined graph/read fraction is genuinely local. No SOTA claim follows from
this cycle.

Artifacts:

- `work/phase0-context-audit/real1m/h0/`
- `work/phase0-context-audit/real1m/h0-low-k/`
- `work/phase0-context-audit/real1m/raw-read-audit.tsv`
- `work/phase0-context-audit/real1m/raw-read-audit-k23.tsv`
- `work/phase0-context-audit/real1m/raw-read-audit-k27-c2.tsv`
- `work/phase0-context-audit/real1m/raw-read-audit-k23-c2.tsv`
- `work/phase0-context-audit/correction-hotpath-exact-ab/`

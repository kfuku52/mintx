# Decision Fidelity Performance Cycle v7

## Outcome

The v7 cycle accelerates proper-mate exact mapping without changing the
assembled sequence catalog. Candidate sequences are indexed every 16 bases.
For an exact A/C/G/T placement, exactly one of the first 16 read k-mer windows
is phase-aligned to an indexed candidate position; scanning the rest of the
read cannot reveal an additional placement. v7 therefore verifies postings
from only that prefix. Reads containing an unencodable base retain the prior
full scan.

| Metric | v6 | v7 | Change |
|---|---:|---:|---:|
| MCC | 0.921486 | 0.921486 | 0 |
| Switch AUPRC | 0.843418 | 0.843418 | 0 |
| Gene-DE false-positive rate | 0.003117 | 0.003117 | 0 |
| Full-transcript recall | 0.510972 | 0.510972 | 0 |
| k-mer precision | 0.993442 | 0.993442 | 0 |
| k-mer recall | 0.840227 | 0.840227 | 0 |
| Path-chimera rate | 0.066211 | 0.066211 | 0 |
| Mean assembly time | 13.348 s | 11.383 s | -14.7% |
| Median assembly time | 14.401 s | 12.109 s | -15.9% |
| P95 assembly time | 19.006 s | 17.137 s | -9.8% |
| Mean end-to-end time | 19.516 s | 18.245 s | -6.5% |
| Median end-to-end time | 20.833 s | 18.941 s | -9.1% |
| P95 end-to-end time | 25.477 s | 24.792 s | -2.7% |

Assembly time improved in all 25 cases. The per-case reduction ranged from
2.4% to 28.3%. Mean assembly peak RSS moved by -0.5%; mean end-to-end peak RSS
moved by +0.04%, which is effectively unchanged.

## Exact-mapping optimization

The candidate index now carries its sampling step together with its postings.
For a candidate placement beginning at offset `s` and an index step `d`, one
read position in `0..d` satisfies `(s + read_position) mod d = 0`. If the read
has fewer than `d` k-mer windows, v7 scans all of them as before. This reduces
the common 100-base, k=31 read from 70 encoded lookup windows to at most 16 per
orientation.

The optimization applies to both primary proper-mate scoring and optional
fragment-likelihood evidence views. It does not change candidate generation,
support thresholds, ranking, or final output selection.

## Accuracy probes rejected during this cycle

The first accuracy probe joined singleton-anchored unitigs only when one
candidate provided two exact anchors to two records in the same output gene,
the bridge had an internal singleton-k-mer run, the joined sequence was
unique, and it added novel k-mers. It reconstructed truth transcript `g81_i1`
exactly in degraded seed 3 and raised k-mer recall from 0.823117 to 0.824471,
but Switch AUPRC fell from 0.676681 to 0.675384. Retaining both original
partials as well as the new full transcript produced the same loss. The shared
full transcript attracted reads without adding isoform-specific evidence, so
this rule was not promoted.

The second probe relabeled the recovered `g29` record into the fragmented
family without changing any sequence. Decision metrics were unchanged.
Dropping its exact-contained short record was also neutral, while dropping the
recovered record worsened the `g29` switch score and k-mer recall. The remaining
accuracy bottleneck is therefore read allocation across equivalence classes,
not a gene-name or simple containment defect.

The candidate diagnostic now emits singleton-anchored assigned unitigs with
truth-free topology fields: solid and singleton k-mer counts, longest solid
run, leading and trailing singleton runs, internal singleton-run count, and
maximum internal singleton-run length. This preserves the evidence needed for
the next quantifiability-aware design without changing normal FASTA output.

## Competitor position

| Tool | MCC | Switch AUPRC | Gene-DE FPR | Full recall | k-mer recall | Chimera rate | E2E | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MinTx v7 | 0.921 | 0.843 | 0.0031 | 0.511 | 0.840 | 0.066 | 18.24 s | 906 MiB |
| rnaSPAdes | 0.914 | 0.431 | 0.0094 | 0.347 | 0.869 | 0.212 | 16.78 s | 902 MiB |
| TransLiG | 0.924 | 0.908 | 0.0062 | 0.586 | 0.882 | 0.186 | 19.01 s | 902 MiB |
| RNA-Bloom | 0.920 | 0.916 | 0.0068 | 0.523 | 0.869 | 0.126 | 21.84 s | 2,668 MiB |
| Trinity | 0.928 | 0.929 | 0.0052 | 0.600 | 0.909 | 0.215 | 821.86 s | 1,034 MiB |

v7 moves MinTx ahead of TransLiG on mean end-to-end time while retaining the
best false-positive and chimera rates in this panel. rnaSPAdes remains 1.47
seconds faster on E2E. Switch AUPRC and full-transcript recall remain the main
quality gaps.

## Safety checks

- All 25 cases completed successfully.
- Sequence records and record order match v6 in 25/25 cases.
- Every compared decision-fidelity and assembly-quality field matches v6 in
  25/25 cases.
- Raw FASTA hashes match in 10/25 cases. The other 15 differ only because the
  current output includes the pre-existing zero-valued
  `proper_mate_fragment_likelihood_support` header field; normalized headers
  match in 25/25 cases.
- The sparse-index test checks every marker phase, and a separate test checks
  fallback behavior after an invalid marker.
- `cargo fmt --check`, `cargo check --all-targets`, and the full Rust suite pass.

## Next accuracy boundary

Do not promote shared full transcripts merely because they improve physical
reconstruction. The next accuracy cycle should estimate a candidate's effect
on within-gene read equivalence classes before promotion. A candidate should
be accepted only if it adds isoform-discriminating fragment classes or reduces
fragmentation without collapsing existing discriminating classes. The 25-case
panel is a development set; any material threshold should then be frozen and
checked on a sealed holdout before making a SOTA claim.

## Artifacts

- `work/decision-fidelity-v7-prefix-window/decision_fidelity_runs.tsv`
- `work/phase1-two-anchor-diagnostic/seed3_degraded/singleton-candidates.fa`
- `work/phase1-two-anchor-diagnostic/seed3_degraded/candidates.per-record.tsv`
- `work/phase1-two-anchor-probe/seed3_degraded/`
- `work/phase1-two-anchor-decision/`
- `work/phase2-relabel-recovered-decision/`

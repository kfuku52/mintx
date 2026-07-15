# Cycle 980: unassigned unitig gene recovery

## Objective

Cycle 980 continues the partial-to-full work after Cycle 979. It first tests
whether longer direct-read chains can close recovered unitig-only isoforms,
then audits the remaining pure read-unitig candidate surface for sequence that
was discarded only because no candidate gene had been assigned.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Rejected terminal-chain expansion

The Cycle 979 direct-read cap was raised experimentally from 300 to 900 bases
and the maximum scan passes from 16 to 64. Only core Arabidopsis seed 2 and
independent yeast seed 5 extended further. Their chains stopped after 32 and
18 passes, respectively, before reaching the new limits.

Both records remained truth-contained, but strict full, full+contained, 90%
single-record recall, and k-mer recall were unchanged. The only panel effect
was a very small mean-best-record increase. The limiting factor is therefore
the absence of another exact read carrier, not the cap or repeated scanning.
The expansion and a proposed carrier index were not promoted.

## Diagnosis

Cycle 978 requires a pure read-unitig candidate to have an assigned gene.
After Cycle 979, 56 pure read-unitig candidates still contribute novel k-mers
but have `candidate_gene=none`. Many are nearly identical to one existing gene
family over a long continuous run, with a short novel terminal segment.

A truth-free gate was selected across all 18 panel cases and ten holdouts. An
unassigned candidate must:

- contain only read-unitig path members and no native or bridge member;
- have raw proper-mate support of at least 5;
- contribute at least 8 canonical k-mers absent from the final output;
- share at least 80% of its k-mers with one existing MinTx gene;
- give that gene at least a 90% shared-k-mer margin over the runner-up;
- contain a continuous shared-k-mer run of at least three observed read
  lengths; and
- be the deterministic novel-k-mer leader for that inferred gene.

The gate selects 15 records across the 18-case panel: six core, five
independent, and four unseen. One additional record is selected on mouse seed
2. All 16 are contained in a truth transcript and introduce zero false novel
k-mers. The rejected low-support false candidate demonstrates why read-unitig
purity alone is insufficient.

## Implementation

MinTx now builds a canonical k-mer union for every final gene and a compact
k-mer-to-gene-owner inverted index. Unassigned pure read-unitig candidates are
scored only against genes reached through that index. This replaced an initial
all-candidate-by-all-gene scan while preserving byte-identical output.

At most one eligible candidate is appended per inferred gene. It receives the
next normal `MinTx_cN_gN_iN` identifier and the marker
`component_spanning_final_unassigned_unitig_gene_recovery=1`. Seven new summary
fields expose structural, assigned, eligible, and added counts, bases, and
novel k-mers. A focused test locks long unique overlap, margin rejection,
support rejection, identifier assignment, marker, and counters.

Across the panel, 573 structural candidates become 275 uniquely gene-assigned
candidates. Sixteen pass support and novelty, representing 15 genes. The final
15 records add 16,990 bases and 781 novel k-mers without adding a gene group.

## Current performance

All rows below are current Cycle 980 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and resources are reported only for the controlled common A1+Y1 workload.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 980 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | **0.999848** | **0.925174** | **6.06** | **73.46** |
| 980 | core seeds 1-3 | 0.140000 | 0.183333 | 0.786667 | 0.756667 | 0.812470 | 0.823814 | 545 | 296 | 35 | 0.064220 | 49 | 0.999732 | 0.915803 | n/m | n/m |
| 980 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.753333 | 0.733333 | 0.804596 | 0.814229 | 585 | 299 | 42 | 0.071795 | 54 | 0.999514 | 0.902858 | n/m | n/m |
| 980 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.763333 | 0.740000 | 0.809342 | 0.835290 | 586 | 301 | 49 | 0.083618 | 66 | 0.999164 | 0.912333 | n/m | n/m |
| 980 | **all 18** | **0.128889** | **0.174444** | **0.767778** | **0.743333** | **0.808803** | **0.824444** | 1,716 | 896 | 126 | **0.073427** | 169 | **0.999470** | **0.910331** | n/m | n/m |

Relative to Cycle 979, full+contained recall gains two of 900 truth
transcripts, one in independent seeds and one in unseen seeds. Mean transcript
coverage rises from 0.808141 to 0.808803, mean best-record coverage from
0.824225 to 0.824444, and k-mer recall from 0.909506 to 0.910331. Exact,
strict-full, and 90% single-record recall are unchanged. Records rise by 15;
gene groups, chimeric records, and uncontained records are unchanged.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
current Cycle 980 MinTx runs with the established external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 980 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.814562** | **0.831442** | 196 | 101 | 10 | 0.051020 | 16 | 0.999848 | 0.925174 | **6.06** | **73.46** |
| 980 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.59** | **55.64** |
| 980 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 980 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 980 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the external assemblers on full+contained recall, 90%
single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It is 1.33x faster and uses 36% less peak
RAM than rnaSPAdes. The new pass costs about 2.2% wall time and 1.9% peak RAM
relative to Cycle 979. MinTx is still not across-the-board SOTA: exact and
strict-full recall only tie Trinity, and k-mer recall remains below all three
external tools.

## Holdouts and resources

Nine of ten broader holdouts are byte-identical to Cycle 979: human seeds 1-3,
mouse seeds 1 and 3, fresh Arabidopsis and yeast, and precise
Arabidopsis/yeast. Mouse seed 2 adds one truth-contained record with 17 true
novel k-mers and no false novel k-mer. Its k-mer recall rises from 0.736188 to
0.736711 and mean transcript coverage from 0.228506 to 0.228593. Chimeric and
uncontained counts are unchanged.

Eight controlled common-panel replicates give a median paired wall time of
6.060 seconds and maximum peak RSS of 73.46 MB. Precise gives 2.590 seconds and
55.64 MB. Every repeated FASTA has one SHA-256 per case, and precise A1/Y1 are
byte-identical to Cycle 979.

## Verification

- the truth-free Rust output matches the Python counterfactual by sequence
  multiset in all 18 panel cases and all ten holdouts;
- all 15 selected panel records and the selected mouse record are
  truth-contained and introduce zero false novel k-mers;
- indexed and initial all-gene-scan Rust outputs and summaries are byte
  identical across all 28 cases;
- full Rust tests: 459/459 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- repository-wide `cargo clippy --all-targets -- -D warnings` remains blocked
  by the same 109 pre-existing warnings; none point to a Cycle 980 added line.

Artifacts:

- `work/cycle944-generalization/cycle980-final/`
- `work/cycle944-generalization/cycle980-rust/`
- `work/cycle944-generalization/cycle980-rust-aggregate.tsv`
- `work/cycle944-generalization/cycle980-final-holdout/`
- `work/cycle944-generalization/cycle980-holdout/`
- `work/cycle944-generalization/cycle980-default-resource/`
- `work/cycle944-generalization/cycle980-precise-resource/`
- `work/cycle944-generalization/cycle980-cap-probe/`

## Decision and next boundary

Promote the indexed unassigned-unitig gene-recovery pass. It improves
full+contained recall and k-mer recall on independent and unseen seeds, plus a
mouse holdout, while holding every measured artifact count and gene-group count
constant. The resource cost remains within the speed and RAM objective.

Strict-full recall did not move. The selected unitigs overlap an existing gene
over most of their length and often contribute a short novel terminal. The
next cycle should test exact terminal unions between each newly assigned
unitig and its inferred gene records, preferring replacement or one combined
isoform over two partial records. That is the clearest route to convert this
Cycle 980 interval-recall gain into single-record full recall while reducing
record inflation.

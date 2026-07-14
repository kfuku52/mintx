# Cycle 965: two-round nested terminal chain

## Goal

Cross a terminal gap that no single read spans by re-anchoring the existing
transformed-record overhang gate after its first accepted extension. Preserve
the same support, mate, conflict, length, count, and artifact boundaries used
in Cycle 964.

`MinTx default` remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile, formerly called risky. It is
separate from conservative `MinTx precise` (`--component-preset
degraded-recall`). Swiss-Prot guidance remains off.

## Residual diagnosis

The all-record 50-base terminal probe was rerun against the Cycle 964 output,
so the 15 accepted first-round extensions became part of the new terminal
anchors. Only one additional transformed-record candidate passed the unchanged
truth-free gate across all 18 Arabidopsis and yeast degraded cases:

- case: previously unseen Arabidopsis seed 9;
- record: `MinTx_c0_g26_i1`;
- truth reached: `AT3G48330.2`, 788 bases;
- first round: 8 suffix bases, raw support 4, compatible support 16, mate
  support 4;
- second round: 8 suffix bases, raw support 1, compatible support 6, mate
  support 1; and
- incompatible support: zero in both rounds.

The Cycle 964 record was 950 bases and stopped eight truth bases short. The
second round produces a 958-base record containing the complete 788-base
truth. It therefore becomes strict full and full+contained, but not an exact
sequence because it retains supported extra flanks. The record also stops
being classified as chimeric by the path evaluator. A third-round diagnostic
found no passing candidate, so unbounded iteration has no observed benefit.

## Truth-free implementation

The first candidate map is explicitly released after proposal extraction. If
and only if a transformed record was replaced in round one, MinTx then:

1. rebuilds exact 50-base terminal anchors for those replaced record indices;
2. streams the paired FASTQ files one more time;
3. applies the same raw >=1, compatible >=3, mate >=1, conflict 2:1, and total
   added <=15-base gate; and
4. replaces the record in place only when the result is nonredundant.

The maximum is fixed at two rounds. Proper-mate records, ordinary selected
records, and records without a successful first transformed extension are not
admitted to the second pass. No reads or read index are retained in memory.

Across all 18 cases, the first round retains its 15 replacements and 83 suffix
bases. Twelve cases perform a second scan; one candidate is found and applied,
adding eight suffix bases:

| Cycle | stage | eligible records | scan passes | candidates | applied | redundant | prefix bases | suffix bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 965 | transformed round 1 | 136 | 18 | 15 | 15 | 0 | 0 | 83 |
| 965 | transformed round 2 | 15 | 12 | 1 | 1 | 0 | 0 | 8 |

Seven new stitch-summary fields report the maximum rounds, scan passes, and
second-round candidate, replacement, redundancy, and added-base counts. FASTA
headers report `transformed_nested_overhang_round=1` or `2` with side-specific
raw, compatible, and mate supports.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Core resources are six serial release runs. Common resources
are means from eight interleaved post-warm-up measurements per organism, with
the two organism runtimes summed.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 965 | common A1 + Y1 | 0.140000 | 0.190000 | 0.750000 | 0.750000 | 0.782520 | 0.799929 | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | 5.33 | 65.6 |
| 965 | core seeds 1-3 | 0.140000 | 0.170000 | 0.753333 | 0.730000 | 0.795665 | 0.798563 | 525 | 294 | 36 | 0.068571 | 47 | 0.999718 | 0.887784 | 16.49 | 66.9 |
| 965 | independent seeds 4-6 | 0.126667 | 0.150000 | 0.730000 | 0.706667 | 0.797785 | 0.799537 | 567 | 298 | 42 | 0.074074 | 49 | 0.999599 | 0.890890 | n/a | n/a |
| 965 | unseen seeds 7-9 | 0.116667 | 0.150000 | 0.740000 | 0.720000 | 0.804618 | 0.817606 | 574 | 299 | 49 | 0.085366 | 61 | 0.999159 | 0.898378 | n/a | n/a |
| 965 | all 18 cases | 0.127778 | 0.156667 | 0.741111 | 0.718889 | 0.799356 | 0.805235 | 1,666 | 891 | 127 | 0.076230 | 157 | 0.999492 | 0.892351 | n/a | n/a |

Across all 900 truths, one previously unseen transcript moves to strict full,
full+contained, and >=90% single-record recovery. Mean best one-record coverage
increases by 0.000994 and chimeric records fall by one. Exact recall, mean
transcript coverage, records, gene groups, and uncontained records are
unchanged. K-mer precision and recall increase slightly.

Human seeds 1-3, mouse seeds 1-3, fresh-RNA Arabidopsis and yeast, and the two
common precise runs are sequence-multiset identical to Cycle 964. All ten
species/condition/profile holdouts are exact no-ops.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. Cycle 965
MinTx default is a current release rerun. Precise and external rows are locked
same-read artifacts.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 965 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.782520** | **0.799929** | 189 | 100 | 10 | 0.052910 | 16 | 0.999835 | 0.887093 | 5.33 | 65.6 |
| 965 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 965 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 965 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 965 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads the three
external assemblers on full+contained recall, >=90% one-record recall, both
coverage means, k-mer precision, and every listed artifact measure. It remains
about 1.51x faster and uses about 43% less RAM than rnaSPAdes. Broad k-mer
recall remains the main quality deficit against all three external assemblers.

The controlled baseline measured 5.169 seconds and 66.377 MB; Cycle 965
measured 5.326 seconds and 65.635 MB. The two-round chain therefore costs about
3.0% runtime while reducing mean peak RSS by about 1.1%. This is an accepted
Pareto trade: a small speed loss buys a strict unseen-seed full conversion and
one fewer chimeric record while preserving the large rnaSPAdes speed/RAM lead.

## Verification

- Rust release outputs match the accepted Python counterfactual sequence
  multiset in all 18 seed 1-9 cases;
- common A1 and Y1 FASTA and summary outputs are byte-identical over three
  independent release runs each;
- ten species/condition/profile holdouts are sequence-multiset exact no-ops;
- the stitch summary has 394 fields in both header and data row;
- `cargo fmt --check`, `cargo check --all-targets`, and release build passed;
- full Rust tests: 436/436 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 51/51 passed;
- `git diff --check` passed; and
- strict clippy still reports 82 pre-existing production-target errors, with
  no Cycle 965 line reported.

Artifacts:

- `work/cycle944-generalization/cycle965-residual/`
- `work/cycle944-generalization/cycle965-second-round-c3/`
- `work/cycle944-generalization/cycle965-rust/`
- `work/cycle944-generalization/cycle965-holdout/`
- `work/cycle944-generalization/cycle965-determinism/`
- `work/cycle944-generalization/cycle965-resource/`
- `work/cycle944-generalization/cycle965-resource-ab/`

## Decision and next boundary

Promote the bounded two-round chain. It produces a strict full conversion on a
previously unseen seed, reduces chimeric count, changes no output-count or
uncontained guardrail, and is an exact no-op on ten broader holdouts. The
three-percent runtime cost is small relative to the retained external-tool
speed lead.

No third exact-anchor round is available. The next longer-gap boundary needs
an insert-consistent mate-landing graph or a graph-consensus bridge rather than
another direct terminal re-anchor. Proper-mate support-one extension remains
closed because the broad surface is unsafe.

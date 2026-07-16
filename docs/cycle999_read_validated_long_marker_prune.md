# Cycle 999: read-validated long-marker pruning

Cycle 999 removes low-count records whose short k-mers are redundant but whose
candidate-specific long-range ordering is unsupported by every input read. It
removes two records on the 18-case panel; both are chimeric and uncontained.
All recall, coverage, and k-mer metrics are unchanged.

## Diagnosis

Small same-gene k-mer novelty alone was not a safe compaction signal. Among
records with one to four unique 25-mers, most were truth-supported partials.
Even zero-novel low-count records included both useful partials and chimeric
paths.

The discriminating signal was sequence order beyond the assembly k. For each
zero-novel low-count record, the audit constructed canonical 51-mers absent
from every other output record in the same gene. Three records had such long
markers:

| Cycle | panel case | 51-mer markers | markers observed in reads | truth classification | decision |
|---:|---|---:|---:|---|---|
| 999 | independent Arabidopsis seed 5 | 20 | 20 | truth-contained | retain |
| 999 | independent yeast seed 4 | 26 | 0 | chimeric/uncontained | prune |
| 999 | independent yeast seed 6 | 26 | 0 | chimeric/uncontained | prune |

The yeast result reproduces across two independent seeds. The useful
Arabidopsis record is directly protected by read-spanning evidence. Truth is
used only for this diagnosis and outcome classification, never by the runtime
rule.

## Implementation

The final stitch stage applies the following gates in order:

1. consider only records marked `selection_source=low_count_candidate`;
2. require every canonical assembly-k k-mer to remain in another record of
   the same gene;
3. require at least one candidate-specific canonical 51-mer;
4. scan both read files and retain the record if any input read contains one
   such 51-mer; and
5. prune an unsupported record only when it is the sole unsupported candidate
   in that gene.

The 51-mers are represented exactly as rolling two-bit `u128` values. No hash
collision or reverse-complement string allocation is involved. Read files are
rescanned only when a record survives the first three gates. Per-gene short
k-mer maps are released before read scanning, which keeps the active-case RSS
cost below 1 MB in the final A/B run.

Exact 51-mer support is a strong local phasing observation, not proof that the
entire transcript is correct. Conversely, a true low-abundance transcript in
a sufficiently high-error library may lack an exact 51-mer carrier. The
low-count provenance, complete short-k-mer redundancy, and single-unsupported
candidate gates deliberately restrict that residual risk.

The stitch summary records the marker length, short-k-mer-redundant records,
long-marker candidates, candidate marker count, read-supported records, and
filtered records. A regression test fixes both unsupported pruning and
read-supported retention.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 999 | common A1 + Y1 | 0.140000 | 0.190000 | 0.830000 | 0.790000 | 0.822125 | 0.834429 | 208 | 107 | 8 | 0.038462 | 14 | 0.999850 | 0.946681 |
| 999 | core seeds 1-3 | 0.143333 | 0.190000 | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 592 | 331 | 30 | 0.050676 | 45 | 0.999744 | 0.946665 |
| 999 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.803333 | 0.760000 | 0.826219 | 0.828886 | 635 | 333 | 36 | 0.056693 | 48 | 0.999540 | 0.948605 |
| 999 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 643 | 333 | 43 | 0.066874 | 60 | 0.999190 | 0.948620 |
| 999 | all 18 cases | 0.130000 | 0.176667 | 0.814444 | 0.762222 | 0.827015 | 0.835537 | 1,870 | 997 | 109 | 0.058289 | 153 | 0.999491 | 0.947963 |

The final implementation identifies ten short-k-mer-redundant low-count
records, three 51-mer candidates carrying 72 markers, one read-supported
record, and two filtered records. Production FASTAs match the accepted
counterfactual in all 18 cases. Removing the two records changes no measured
sequence-quality value.

## Current tool comparison

The comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
External and precise rows are locked same-read artifacts. Cycle 999 default
was freshly rerun. Runtime is the median summed organism time; MinTx RSS is
the mean over 16 fixed-binary A/B measurements.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 999 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 208 | 107 | 8 | **0.038462** | **14** | **0.999850** | 0.946681 | **7.200** | **68.72** |
| 999 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | 0.042017 | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 999 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 999 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 999 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx leads the external tools in full+contained recall, >=90% recall, both
coverage means, k-mer precision, speed, RAM, chimeric rate, and uncontained
count, and ties Trinity on exact and strict-full recall. It is not
across-the-board SOTA: Trinity retains higher k-mer recall, and the external
assemblers still emit fewer records.

## Holdouts and resources

All ten holdouts are sequence-identical to their pre-rule outputs. Precise
Arabidopsis has one 51-mer candidate, which is retained by exact read support;
the other holdouts do not reach the long-marker gate.

| Cycle | holdout set | cases | 51-mer candidates | read-supported | filtered | changed FASTAs | metric regressions |
|---:|---|---:|---:|---:|---:|---:|---:|
| 999 | fresh Arabidopsis + yeast | 2 | 0 | 0 | 0 | 0 | 0 |
| 999 | human seeds 1-3 | 3 | 0 | 0 | 0 | 0 | 0 |
| 999 | mouse seeds 1-3 | 3 | 0 | 0 | 0 | 0 | 0 |
| 999 | precise Arabidopsis + yeast | 2 | 1 | 1 | 0 | 0 | 0 |
| 999 | all holdouts | 10 | 1 | 1 | 0 | 0 | 0 |

Resources use eight interleaved post-warm-up fixed-binary A/B runs. Common
organism times are summed by replicate; common RSS pools the 16 processes.

| Cycle | path | seconds median | seconds mean | peak RSS median MB | peak RSS mean MB |
|---:|---|---:|---:|---:|---:|
| 999 | common A1 + Y1 | 7.200 | 7.289 | 68.30 | 68.72 |
| 999 | active independent yeast seed 4 | 3.365 | 3.393 | 68.06 | 68.07 |

In the same A/B run, the fixed baseline measured 7.160/7.108 seconds
median/mean and 70.33/70.50 MB RSS median/mean on common. The active baseline
measured 3.365/3.334 seconds and 67.19/67.15 MB. The common runtime difference
is small and noisy; the active read scan adds about 0.06 seconds and 0.9 MB.

## Verification

- final optimized all18 outputs are byte-identical to the first production
  implementation and sequence-identical to the accepted counterfactual;
- ten species, condition, and profile holdouts have no output changes;
- full Rust tests: 480/480 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check`
  pass.

Artifacts:

- `work/cycle944-generalization/cycle999-small-novel-record-audit.tsv`
- `work/cycle944-generalization/cycle999-long-marker-read-audit.tsv`
- `work/cycle944-generalization/cycle999-unsupported-long-marker-prune/`
- `work/cycle944-generalization/cycle999-final-v2/`
- `work/cycle944-generalization/cycle999-holdout/`
- `work/cycle944-generalization/cycle999-resource-ab/`
- `work/cycle944-generalization/cycle999-active-resource-ab/`

## Decision and next boundary

Promote the read-validated long-marker prune. It is another exact quality
Pareto improvement on the measured panel and adds a reusable phasing primitive
for distinguishing sequence-content coverage from sequence-order support.

The remaining SOTA gap is no longer dominated by zero-novel low-count records.
The next cycle should use the same exact long-marker primitive earlier in path
selection, where it can reject unsupported recombinations before they consume
output budget, and should separately investigate safe graph-supported paths
that can raise k-mer recall toward Trinity without increasing chimeras.

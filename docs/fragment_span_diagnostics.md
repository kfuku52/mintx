# Fragment-span diagnostics

## Purpose

MinTx currently accepts an exact paired-read placement as proper when its
start-to-start span is inside the configured window (180--340 bases by
default).  The final equivalence class retains candidate membership and count,
but not the placement, span, orientation, or implied outer fragment length.

The optional diagnostics added for the fragment-likelihood work stream expose
those observations without changing candidate generation, selection, or the
primary FASTA.

## Usage

From `assemble`:

```text
mintx assemble \
  -1 reads_1.fq -2 reads_2.fq -o out.fa \
  --continuous-full-proper-mate-span-diagnostics-out out.fragment-spans.tsv
```

From the standalone `stitch` command:

```text
mintx stitch ... \
  --proper-mate-span-diagnostics-out out.fragment-spans.tsv
```

The output has one row per ordered exact placement.  `within_current_span=1`
marks placements that contribute to the existing proper-mate equivalence
classes.  Rows with `within_current_span=0` are diagnostic only.  Recording
them is necessary because estimating an empirical fragment distribution from
the already truncated 180--340 window would reproduce the existing bias.

Summarize a diagnostic file with:

```text
python3 bench/analyze_fragment_span_diagnostics.py \
  out.fragment-spans.tsv \
  --summary-out out.fragment-spans.summary.tsv \
  --component-out out.fragment-spans.components.tsv
```

The calibration distribution uses pair/gene groups with one candidate and one
placement.  Ambiguous groups are reported as span-informative when competing
candidates imply different outer-fragment-length multisets.  Orientation is
reported separately: candidate sequences can be represented on either strand,
so an orientation difference is not by itself evidence for one transcript.

## Initial Phase 0 observations

These measurements are diagnostic and do not establish an accuracy gain.

- A 5,000-pair smoke data set produced 19,656 ordered placement rows.  Only
  244 were inside the current start-span window.  Unique calibration
  placements increased from 12 inside the window to 650 without truncation;
  the recovered outer fragment lengths ranged from 180 to 255 bases.
- The same smoke data had no ambiguous pair/gene group with different implied
  spans, making it a useful negative control.
- One decision-fidelity ambiguity sample produced 41,907 placement rows and
  5,253 ambiguous pair/gene groups.  Of those, 532 (10.1%) had different
  implied fragment-length signatures.  Restricting observations to the
  current window left 157 informative groups (4.7% of current-window ambiguous
  groups).
- Diagnostic and non-diagnostic smoke runs produced byte-identical primary
  FASTA and stitch summary files.

These results justified a shadow fragment-likelihood scorer, but not by
themselves a production selector change.

## Phase 1 likelihood and truth gate

The analyzer can fit a Gaussian KDE to the unambiguous placements, score all
ordered placements, and compare the result with current-window evidence:

```text
python3 bench/analyze_fragment_span_diagnostics.py \
  out.fragment-spans.tsv \
  --summary-out out.fragment-spans.summary.tsv \
  --scores-out out.fragment-scores.tsv
```

For simulated post-hoc evaluation only, add the candidate and truth FASTAs:

```text
  --candidate-fasta out.candidates.fa \
  --truth-fasta reads.transcripts.fa
```

Truth is not used to estimate the fragment distribution or candidate scores.
Across five ambiguity A1 cases plus one clean A1 case, the direct KDE-weighted
score evaluated 384 gene groups.  Relative to the production raw-pair rank,
the best truth-supported rank improved in 15 groups and worsened in none;
truth-supported top-1 groups increased from 368 to 381.  The direct weighted
sum was both simpler and stronger than the EM shadow score, so it is the
implemented experimental rank.

The opt-in assembly probe is:

```text
mintx assemble -1 reads_1.fq -2 reads_2.fq -o out.fa \
  --continuous-full-proper-mate-fragment-likelihood
```

This is intentionally not a default.  Full assembly replay on the same six
cases produced identical sequence sets in five cases.  In the sixth it removed
one redundant truth-contained record without changing k-mer recall, full
transcript recall, mean transcript coverage, k-mer precision, or the chimeric
record count.  Candidate-rank improvement therefore does not currently
translate into a transcript-recovery improvement at this insertion point.

## Multi-view prototype

`score_fragment_candidate_views.py` scores one fixed candidate FASTA with
several samples or insert-size libraries.  Each view estimates its own
fragment distribution; scores are normalized within gene and then averaged,
so a deeper library does not automatically dominate:

```text
python3 bench/score_fragment_candidate_views.py \
  --candidates A1.candidates.fa \
  --view A1 A1/reads_1.fq A1/reads_2.fq \
  --view A2 A2/reads_1.fq A2/reads_2.fq \
  --view A3 A3/reads_1.fq A3/reads_2.fq \
  --scores-out A123.scores.tsv \
  --summary-out A123.summary.tsv
```

On seed 2, 3, and 4 ambiguity panels, adding A2/A3 to the fixed A1 candidate
set improved one truth-supported top-1 gene group per seed and worsened none.
The corresponding Rust integration accepts repeated extra views:

```text
mintx assemble -1 A1/reads_1.fq -2 A1/reads_2.fq -o out.fa \
  --continuous-full-proper-mate-view A2/reads_1.fq A2/reads_2.fq \
  --continuous-full-proper-mate-view A3/reads_1.fq A3/reads_2.fq
```

The three complete multi-view assembly replays nevertheless left recall,
precision, mean coverage, and chimera counts unchanged.  The downstream
selector retains up to ten candidates per gene-like group, so top-rank changes
are usually absorbed.  Promotion should stop here until a later, diversity-
aware final selector can consume the improved ranking without discarding
isoforms.  A blanket top-1 or aggressive truncation experiment is not justified
by these results.

## Outer-fragment span probe

The historical 180--340 proper-mate window is applied to read start-to-start
distance. For libraries whose reported insert size is the outer fragment
length, this shifts the accepted distribution by roughly one downstream read
length. The opt-in probe below applies the same window directly to the outer
fragment length while preserving the historical default for controlled real-
data comparison:

```text
mintx assemble -1 reads_1.fq -2 reads_2.fq -o out.fa \
  --continuous-full-proper-mate-outer-fragment-span
```

The corresponding standalone stitch option is
`--component-spanning-proper-mate-outer-fragment-span`. The report records
`component_spanning_proper_mate_span_metric` so benchmark outputs cannot mix
the two interpretations silently.

The extra view is streamed into a `(candidate, fragment length)` count table.
On the 5,000-pair smoke case, one repeated extra view changed wall time from
29.63 to 30.06 seconds and maximum RSS from 73,158,656 to 73,912,320 bytes in
the local debug build; the output FASTA remained byte-identical.  Default mode
also remains byte-identical to the pre-feature FASTA and stitch summary.  The
default report differs only in measured phase timings.

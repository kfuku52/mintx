# Cycle 997: mate-validated support-leader overhang

Cycle 997 extends the strict phased support leader introduced in Cycle 996
with terminal sequence carried by an exact read overlap. The extension is
accepted only when the carrier's mate maps strongly back to the same candidate.
This recovers 22 additional truth bases without adding records, chimeras, or
uncontained contigs.

## Diagnosis

Proper-mate equivalence classes did not provide a safe rule for promoting the
six broader Cycle 996 leaders. The one safe leader and the six known chimeric
leaders all lacked full-path unanimous support. The safe leader also had zero
minimum member support and zero minimum edge support across its equivalence
classes. Short inserts can rank these paths but cannot phase every branch in a
long candidate, so the broader promotion rule remains rejected.

The accepted independent Arabidopsis seed-4 leader was 1,789 bp and covered
97.65% of `AT5G62260.3`. Exact terminal-read probing found:

| Cycle | side | extension bases | compatible support | mate support | distinct candidate k-mers in mate | decision |
|---:|---|---:|---:|---:|---:|---|
| 997 | prefix | 1 | 1 | 0 | 0 | reject |
| 997 | suffix | 22 | 1 | 1 | 126 | accept |

The accepted extension is truth-correct. A second scan found no further exact
read carrier, leaving 41 uncovered truth bases at the distal end. This is a
coverage improvement, not a new strict-full recovery.

## Implementation

The final read-overhang engine now has a `PhasedSupportLeader` scope. It runs
only when the recall-first profile has appended at least one strict phased
leader. For every extension iteration it requires:

1. an exact 50-140 bp terminal overlap;
2. a compatible extension family with the existing conflict guard;
3. paired reads; and
4. at least eight distinct canonical candidate k-mers in the carrier's mate.

Unlike ordinary long-record overhangs, mate validation remains mandatory on
every iteration. The read itself and the strongly mapping mate replace the
usual count-two solid-k-mer requirement for this narrow scope. A carrier with
no mate support is rejected even if its extension is an exact singleton.

The implementation records eligible records, extended records, scan passes,
and prefix/suffix bases in the stitch summary. Reverse complements and source
k-mer sets are materialized only for eligible records; the first version built
them for each gene's longest record and was rejected after an active-case RSS
regression.

One regression test covers both the unsupported rejection and the strongly
mate-supported acceptance.

## Current panel result

Rates and coverage values are macro-averaged over equal 50-transcript cases;
counts are summed. Resources are reported separately below.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 997 | common A1 + Y1 | 0.140000 | 0.190000 | 0.830000 | 0.790000 | 0.822125 | 0.834429 | 210 | 107 | 10 | 0.047619 | 16 | 0.999850 | 0.946681 |
| 997 | core seeds 1-3 | 0.143333 | 0.190000 | 0.823333 | 0.770000 | 0.827371 | 0.832472 | 596 | 331 | 34 | 0.057047 | 49 | 0.999744 | 0.946665 |
| 997 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.803333 | 0.760000 | 0.826219 | 0.828886 | 641 | 333 | 42 | 0.065523 | 54 | 0.999540 | 0.948605 |
| 997 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.816667 | 0.756667 | 0.827455 | 0.845254 | 649 | 333 | 49 | 0.075501 | 66 | 0.999190 | 0.948620 |
| 997 | all 18 cases | 0.130000 | 0.176667 | 0.814444 | 0.762222 | 0.827015 | 0.835537 | 1,886 | 997 | 125 | 0.066278 | 169 | 0.999491 | 0.947963 |

Relative to Cycle 996, all18 mean transcript coverage rises from `0.827002`
to `0.827015`, mean best one-record coverage from `0.835524` to `0.835537`,
and k-mer recall from `0.947940` to `0.947963`. Exact, strict full,
full+contained, >=90%, records, gene groups, chimeras, and uncontained counts
are unchanged. Only independent Arabidopsis seed 4 changes; its accepted
record grows from 1,789 to 1,811 bp.

## Current tool comparison

The common comparison uses the same Arabidopsis seed-1 and yeast seed-1 reads.
External and precise rows are locked same-read artifacts. Cycle 997 default
was freshly rerun and measured.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 997 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.830000** | **0.790000** | **0.822125** | **0.834429** | 210 | 107 | **10** | **0.047619** | **16** | **0.999850** | 0.946681 | **7.320** | **68.90** |
| 997 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.605** | **58.09** |
| 997 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 997 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 997 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx leads these external tools in full+contained recall, >=90% recall, both
coverage means, k-mer precision, speed, RAM, and artifact counts, and ties
Trinity on exact and strict-full recall. It is not across-the-board SOTA:
Trinity retains higher k-mer recall, while rnaSPAdes, Trinity, and RNA-Bloom
emit fewer records.

## Generalization and resources

All 18 optimized production outputs are sequence-identical to the accepted
counterfactual. Fresh Arabidopsis, fresh yeast, human seeds 1-3, mouse seeds
1-3, and both precise profiles are Cycle 996 sequence no-ops.

Common resources use eight interleaved post-warm-up A/B replicates per
organism, with organism runtimes summed. The active result uses eight
interleaved runs of independent Arabidopsis seed 4.

| Cycle | path | seconds median | seconds mean | peak RSS median MB | peak RSS mean MB |
|---:|---|---:|---:|---:|---:|
| 996 | common A1 + Y1 | 7.205 | 7.249 | 71.64 | 71.35 |
| 997 | common A1 + Y1 | 7.320 | 7.330 | 69.88 | 68.90 |
| 996 | active ind-A4 | 3.945 | 3.986 | 69.14 | 69.61 |
| 997 | active ind-A4 | 4.065 | 4.098 | 70.18 | 69.54 |

The active extension costs about 0.12 seconds for one 20,000-read case. It
fires in 1/18 panel cases, and the common path is a gate-zero no-op. RSS is
unchanged within run-to-run variation after the eligible-only allocation fix.
The 16 paired common outputs are sequence-identical between fixed binaries.

## Verification

- final optimized all18 outputs match the accepted Cycle 997 counterfactual;
- ten species, condition, and profile holdouts are Cycle 996 sequence no-ops;
- full Rust tests: 478/478 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed; and
- `cargo fmt --check`, `cargo check --all-targets`, and `git diff --check` pass.

Artifacts:

- `work/cycle944-generalization/cycle997-equivalence-class-audit.tsv`
- `work/cycle944-generalization/cycle997-mate8-counterfactual/`
- `work/cycle944-generalization/cycle997-final-v2/`
- `work/cycle944-generalization/cycle997-holdout/`
- `work/cycle944-generalization/cycle997-resource-ab/`
- `work/cycle944-generalization/cycle997-active-resource-ab/`

## Decision and next boundary

Promote the mate-validated leader overhang. It is a narrowly gated coverage
and k-mer-recall improvement with unchanged records and artifact counts. The
gain is small and does not change strict-full recall, so it should not be
described as SOTA completion.

The remaining 41 terminal bases in the improved transcript have no exact read
carrier. The next cycle should not relax singleton or equivalence-class gates.
It should separate genuine library-end absence from assembly truncation and
test graph- or same-gene-consensus terminal completion only where an
independent source provides the missing sequence.

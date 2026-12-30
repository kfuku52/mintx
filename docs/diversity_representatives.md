# Selecting an existing representative with local phase evidence

Both experiments keep one unmodified primary sequence per original group.
Use the native option to reuse fragment evidence during assembly or the
[standalone selector](#standalone-selector) to compare against a phased FASTA.

## Native phase selection

```sh
mintx assemble -1 r1.fq -2 r2.fq -o full.fa --representative-selection phase
```

This experimental mode requires enabled representatives, standard grouping
and eukaryotic short reads. It uses the fragment links already collected
during path inference. It keeps that index through selection, with no
additional read pass, genotype, donor count, profile or phased FASTA.
The primary catalog and group membership stay fixed. The representative
FASTA, map and group totals follow the new winner. Group totals retain
their values under the new ID. The default remains `standard`.

* In groups of 2–64, examine a binary merge and fork separated by one
  segment with graph span ≤600. Count whole fragments linking oriented
  flanks. A conflict requires zero links across the winner's two flanks
  and at least two linking either flank to the opposite branch.
* A replacement needs at least two links across each conflicting segment
  and zero competing links at every eligible junction on its path.
  If none qualifies, retry with a threshold of one for both conflicts and
  resolutions. This also requires another junction outside the conflicts
  with at least two links each for the chosen and complementary pairings.
* Both paths must have no repeated segments, equal transcript length,
  equal complete ORF length (including zero) and ≥98% ungapped identity
  on either strand. A replacement must still meet the [direct overlap
  rule](v3.md#representative-transcripts) with every member. Prefer higher
  mean graph depth, then primary order. Otherwise retain the original winner.

Fragment counts can include duplicates. A local pairing need not establish
the phase of the entire transcript or the sample's ploidy or pooling status.

### Known-truth comparison

The [per-library results](evidence/diversity_phase_simulations.tsv) use the
[same matching criteria](#known-truth) for all three methods. The first
two panels reuse the earlier evaluation inputs. The two-fragment rule alone
(`strict_locus`) gained 68 compatible source transcripts there. We then
tested the additional reciprocal rule on development seeds 31 and 79,
fixed it and added six new seeds for a separate check. The offline column
uses the standalone selector below. Counts sum across libraries.

| Panel | Runs | Compatible sources, standard → phase | Offline | Exact, standard → phase | Incompatible pairs, standard → phase |
|---|---:|---:|---:|---:|---:|
| Col/Cvi projections | 36 | 4,572 → 4,592 | 4,587 | 640 → 642 | 2,915 → 2,877 |
| Earlier random | 333 | 5,898 → 6,053 | 6,047 | 560 → 581 | 6,623 → 6,377 |
| New single diploid | 150 | 3,024 → 3,082 | 3,097 | 239 → 241 | 4,073 → 3,978 |
| New single 3x–6x | 36 | 303 → 303 | 303 | 23 → 23 | 227 → 227 |
| New pools of 2–16 | 36 | 679 → 677 | 679 | 51 → 50 | 58 → 59 |

Of 222 new runs, 43 gained compatible sources, 174 tied and five lost one
each. The losses were in `donor_de`, `pool2`, `adapter`, `abundance` and
`overdispersion`. All six seed totals improved, but only the diploid
individuals improved in aggregate. The two-fragment rule alone gained 29
with zero losses on these runs. The combined rule gained 56 net, below the
offline gain of 73. These tradeoffs are why phase selection is opt-in.

To reproduce the new random panel with Python 3.11 and a release binary,
run the following from the repository root. The [comparison script](../bench/diversity_phase_selection.py)
checks primary FASTA identity, unchanged groups and unmodified winners.
Only the offline comparison needs a phased FASTA. The suffixes `_0` and
`_1` indicate standard and native phase, respectively.

```sh
python3 bench/diversity_phase_selection.py --mintx target/release/mintx \
  --seeds 912401,912402,912403,912404,912405,912406 --output comparison.tsv
```

### Native results on biological libraries

Phase selection changed 249 of 974,242 winners in [67 libraries](evidence/diversity_phase_libraries.tsv).
Each of the 63 scored libraries retained its bi90, bi95 and low90 reference
counts. The four wheat libraries lack these scores. Using the [parental
marker procedure](#biological-checks) on the changed winners gave mixed
results. Each method can change a different set of winners, so shared-pair
denominators apply only within the corresponding comparison.

| Evaluation subset | Libraries | Swaps | Shared pairs | Switches | Resolved / introduced |
|---|---:|---:|---:|---:|---:|
| Single F1 | 6 | 21 | 125 | 29 → 23 | 16 / 10 |
| Parental RNA pools | 3 | 4 | 10 | 2 → 1 | 2 / 1 |
| Triploid embryo pools | 5 | 57 | 527 | 81 → 70 | 46 / 35 |
| External crosses | 19 | 29 | 118 | 14 → 22 | 6 / 14 |

Switches decreased in nine of the 14 main test libraries and increased in
two. In external crosses they decreased in two libraries and increased in
three. These are proxies for local consistency. In individual bank voles,
reserved reads supported 6,983 → 7,313 of 14,447 exclusive 81-mers per
arm, and all 749 shared genotype calls stayed compatible. In the physical
ten-donor pool, support fell from 234 to 187 of 511 words per arm, with
only four changed winners. Dots in the library table mark unavailable
measurements.

### Native runtime

On a shared Apple M2 Max, macOS 27.3.1, Rust 1.100.1, use
`cargo build --release --locked` and measure the following command with
and without `--representative-selection phase` on the same release binary.
Omit `-2` for single-end reads. Each run writes to its own directory.

```sh
mintx assemble -1 r1.fq.gz -2 r2.fq.gz -t 4 --no-default-outputs -o full.fa \
  --representatives rep.fa --representative-map map.tsv --report report.tsv
```

The [measurements](evidence/diversity_phase_timings.tsv) exclude one warmup
per mode and series. The first series cycles through all six orders of the
pre-change build (`base`), current default (`normal`) and `phase`. The second
alternates normal and phase eight times. After adding the memory-budget
fallback, a third series (`final`) repeats the same comparison four times.
None of the timing runs specifies a memory budget. Primary FASTA hashes and non-resource
report fields agreed. Maps and representatives matched the corresponding
selection in repeat runs. Values below are medians of 18 runs per mode.

| Input | Wall seconds, normal → phase | CPU seconds | Peak MiB |
|---|---:|---:|---:|
| Col/Cvi, 114 balanced, 100k pairs | 0.629 → 0.712 | 0.787 → 0.765 | 41.0 → 40.3 |
| Col/Cvi, 451 deep, 300k pairs | 2.163 → 2.233 | 2.339 → 2.379 | 74.7 → 75.5 |
| SRR649738, 1M reads | 2.618 → 2.977 | 2.910 → 2.871 | 176.2 → 176.6 |
| SRR5120188, 1M pairs | 4.015 → 3.753 | 5.464 → 5.334 | 273.8 → 273.6 |

Across 72 pairs, summed wall time rose from 193.05 to 200.49 seconds
(+3.9%). The final series alone took 65.93 → 67.61 seconds (+2.5%).
The median paired ratio across all series was 0.998, with an interquartile
range of 0.859–1.231. CPU time totaled 205.94 → 204.59 seconds. The spread
precludes a reliable upper bound on overhead. Retaining links may cost
more memory or scratch reads on larger assemblies. These runs exclude
quantification and the separate offline phasing pass.

With `--max-memory`, phase selection can spill the finished link index
to scratch when memory is tight. In a separate two-thread check on
SRR5120188, budgets of 160 and 170 MiB used 8,947,632 bytes of link
scratch and gave identical primary FASTA, representatives and map to
unlimited phase selection. At 205 MiB the index stayed in memory.
At 155 MiB the standard run succeeded but both phase attempts exhausted
the budget. A budget that works with standard selection may need raising.

## Standalone selector

The experimental [selector](../bench/diversity_representatives.py) uses
[short-read phasing](phasing.md) to flag an original winner for reconsideration.
It writes one **unmodified primary** sequence per original group. It improved
haplotype consistency in simulations, mostly in single diploids. Full-length
reference recovery in biological samples stayed flat.

### Try it

Run from the checkout with Python 3.11 or later. Use one short-read assembly
and a fresh output directory. The map must be a plain TSV. Either FASTA can
be gzipped. Supply matching files from the same run. IDs and lengths alone
cannot detect every mix-up.

```sh
mintx assemble -1 r1.fq -2 r2.fq -t 1 --no-default-outputs -o full.fa \
  --representatives rep.fa --representative-map map.tsv --phased-out phased.fa
python3 bench/diversity_representatives.py --assembly full.fa \
  --representative-map map.tsv --phased phased.fa --out trial
```

* `trial/selected.fa` follows the baseline representative order and keeps
  the chosen transcript's primary ID, strand and sequence.
* `trial/choices.tsv` links each original representative to the selected ID,
  with complete ORF length, number of base changes proposed for the original
  winner and both lengths. Join by ID to the **full** catalog for annotations.
  Quantification and annotations of the original representative stay with it.

The selector holds groups fixed. A swap requires a change between the original
winner and its phased copy, and a candidate with no such change. Both must
have equal `orf_aa` (including zero) and lengths within 2% of the winner.
A sampled 19-mer must anchor an ungapped overlap with ≥98% identity covering
≥98% of each sequence on either strand. Minimize length difference, then
prefer longer sequences and finally earlier FASTA order. Missed seeds can
leave the original in place. A candidate may lack phasing evidence entirely.

This is a separate subset for comparison. The map records direct graph overlap
with the **original** winner. Other members need not overlap the new choice.
Keep the native map, graph and downstream products intact. The extra phasing
pass has a [substantial cost](diversity_validation.md#release-costs).
No donor count, ploidy, genotype, expression reference or parental labels
enter the selector.

## Known truth

Use the [simulation rows](evidence/diversity_representative_simulations.tsv).
After exploring 22 alternatives to the baseline on seeds 31 and 79 (98 runs),
we fixed the rule above and scored the remaining 369 runs. These inputs were
previously used in phasing studies. Cases sharing a seed are correlated.

| Evaluation panel | Libraries | Changed / winners | Compatible source transcripts | Exact source transcripts | Incompatible adjacent pairs |
|---|---:|---:|---:|---:|---:|
| Col and Cvi SNP projections | 36 | 32 / 7,805 | 4,572 → 4,587 | 640 → 642 | 2,915 → 2,885 |
| Random single diploid | 225 | 291 / 9,759 | 4,430 → 4,579 | 437 → 437 | 6,223 → 5,952 |
| Random single 3x–6x | 54 | 3 / 2,294 | 463 → 463 | 36 → 36 | 322 → 319 |
| Random pools of 2–16 | 54 | 0 / 2,258 | 1,005 → 1,005 | 87 → 87 | 78 → 78 |

* Use the [random designs and seeds](diversity_validation.md#known-truth-simulations)
  once each, excluding the identical `twin_pool` input. Generate reads with
  `bench.diversity_panel.population` and `bench.diversity_reads` in full mode.
  The projected panel uses three sets of 232 TAIR10 transcripts from 200 genes
  (seeds 114, 228 and 451) with [Col and Cvi substitutions](diversity_validation.md#parental-markers),
  12 read and dosage designs each. `H` is the fraction of simulated transcript
  positions that differ among homologs, averaged over donors. It excludes
  differences confined to distinct donors.
* The primary endpoint (`locus`) counts distinct source transcripts recovered
  in a maximum one-to-one matching. From [the scorer](../bench/diversity_score.py),
  collapse eligible haplotypes to their source transcript before matching.
  Require ≥90% of both lengths, ≥98% identity and compatibility with one
  haplotype at every covered SNP. Count identical sequences on either strand
  once. `exact_locus` requires both ends and every base. `gene` collapses to
  genes instead. Totals sum over libraries. Suffixes `_0` and `_1` denote
  native and reselected winners.
* `major` requires a highest-frequency haplotype. `broad` permits combinations
  of alleles from different copies with up to 2% errors over a near-full
  placement. `bad` counts bases absent from every copy on the best placement.
  This count rose from 933 to 934 in random inputs. Chimera flags and broad
  recovery were unchanged in aggregate. `switches` counts adjacent callable
  pairs incompatible with any single haplotype. Each winner has its own
  placement. Total pair counts stayed at 33,065 and 113,300 respectively.
* Compatible source recovery increased in 12/36 and 92/333 cases with no
  decreases. All three and all nine seed totals improved. Requiring
  `signal=1` (expressed π ≥0.0005 and no positive heterogeneous-excess flag)
  reduced the gains from 15 and 149 to 14 and 137. Abstention counts as no
  positive flag. This exploratory gate is omitted.
* Among swaps, the same adjacent source positions (`same_pair`) accounted
  for 42 resolved and 12 new conflicts in projections, 386 resolved and 112
  new conflicts in random inputs. `shared_before` and `shared_after` count
  conflicts on those pairs. Matched haplotypes below 20% expression
  (`minor_near`) stayed at one and 943 respectively.
* For a different objective, keep the original IDs and take their sequences
  from the phased FASTA. This gave +20 and +281 (`phase_locus_delta`),
  including −1 in the pools. Those sequences can contain new bases.

## Biological checks

Join [library results](evidence/diversity_representative_libraries.tsv) to the
[samples](evidence/diversity_samples.tsv) by ID. In both tables `multi` counts
groups with competitors, `edited` counts winners with proposed edits,
`changed` counts swaps and `groups_of_two` counts swaps in two-member groups.
A dot marks an unavailable measurement.

All 63 libraries with [reference scores](diversity_validation.md) retained
their individual one-to-one bi90, bi95 and low90 counts. The table gives each
count once. Among the 24 main test and 23 external Arabidopsis libraries,
102 and six winners changed. The main set includes one change in a tetraploid
line outside the parental analysis below. One winner changed in the four wheat
libraries, which lack these reference scores.

An exploratory coverage rule gained 270 bi90 matches in the main test set,
130 in external libraries and 420 in voles. It considered candidates retaining
≥90% of both the original ORF length and transcript length. It maximized the
number of 31- and 61-base windows sampled every five bases supported by at
least two fragments at distinct offsets (Q20, either strand). In projections
it added 57 chimera flags and lost 21 highest-frequency matches. In the
random panel it gained 193 compatible source transcripts in aggregate but
lost ground in 78 libraries. We excluded this rule.

For each swap compare the same adjacent genomic SNP coordinates callable in
both transcripts on unique primary alignments. Use the [parental filters](diversity_validation.md#parental-markers)
and exclude split primaries. `usable` counts swaps with shared pairs.
`old_n` and `new_n` include pairs unique to either member. The table below
uses the intersection only. Each group contributes separately.

| Marker subset | Swaps | Shared pairs | Switches | Resolved / introduced |
|---|---:|---:|---:|---:|
| Single F1 | 39 | 130 | 53 → 28 | 38 / 13 |
| Parental RNA pools | 14 | 41 | 14 → 5 | 14 / 5 |
| Triploid embryo pools | 48 | 276 | 77 → 60 | 48 / 31 |
| External crosses | 6 | 54 | 12 → 7 | 6 / 1 |

Switches decreased in 12 of 14 main test libraries with parental markers,
tied in one and increased in one. In 19 external crosses they decreased in
five and tied in 14. This proxy cannot establish the true phase of individuals.

In [bank vole liver](diversity_validation.md#bank-vole-liver), all 19 swaps
were in individual animals. The physical ten-donor pool retained every winner.
On the changed subsets, count strand-normalized 81-mers exclusive to either
subset per library. Reserved reads supported 873/2,388 old and 1,045/2,380 new
words in at least two distinct fragments. Support increased in 12 swaps,
tied in two and decreased in five. All 118 common genotyped calls remained
compatible with the donor. These `vole_*` checks have limited power.

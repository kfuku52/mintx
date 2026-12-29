# Selecting an existing representative with local phase evidence

The experimental [selector](../bench/diversity_representatives.py) uses
[short-read phasing](phasing.md) to flag an original winner for reconsideration.
It writes one **unmodified primary** sequence per original group. It improved
haplotype consistency in simulations, mostly in single diploids. Full-length
reference recovery in biological samples stayed flat.

## Try it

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

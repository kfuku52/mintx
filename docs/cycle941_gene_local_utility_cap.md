# Cycle941: gene-local final utility cap

Cycle940 showed that a support threshold could remove many redundant final
paths without changing exact or >=90% single-record recovery on its locked
panel. Cycle941 tests the remaining post-selection redundancy and adds a
second, guarded budget. The selected implementation retains one primary unit
per MinTx gene, all existing recall-protected units, then fills a 117%-of-gene
record budget by gene-local novel k-mers plus raw proper-pair support.

On a regenerated six-dataset Arabidopsis/yeast panel, Cycle941 reduces 309
records to 293 while preserving all seven exact and all 130 >=90%
single-record recoveries. It also removes ten chimeric and ten uncontained
records. This is a useful Pareto improvement, but the fresh all-tool rerun
shows that final pruning is no longer the main SOTA blocker: MinTx full recall
is below Trinity, rnaSPAdes, and RNA-Bloom on the refreshed truth set.

## Selector

The Cycle940 support selector still runs first. If its output exceeds
`ceil(1.17 * MinTx gene groups)`, Cycle941:

- keeps the highest-ranked support-selected unit in every MinTx gene;
- keeps source-less proper-mate paths, long/dominant terminal paths, and
  strongly phased materialized paths protected by Cycle940;
- treats records sharing one proper-mate `original_candidate` as one atomic
  unit;
- scores another unit by `(new gene-local canonical k-mers + raw pair
  support) / atomic record cost`; and
- recomputes utility only inside the gene changed by the previous selection.

A generation-stamped priority queue preserves the greedy selection order
without rescanning all genes for every retained alternate. With at most four
records per eligible gene, the fill is approximately `O(units log units)`
rather than quadratic in the number of output genes.

The existing safety boundaries are unchanged: fewer than 30 genes and outputs
with more than four records per gene remain no-ops. Six new summary columns
report the target, whether the utility cap ran, retained primary/unit counts,
and the number of records removed by this second budget.

## Fresh six-dataset result

The panel was regenerated in Cycle941 from the current Ensembl Plants and
Ensembl Fungi references. Each run has 50 truth transcripts and 10,000
degraded 150 bp paired-end fragments. These absolute values must not be mixed
with the older locked Cycle940 panel, whose sampled transcript set differs.

| Cycle | selector | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 941 | **gene-local utility cap** | **293** | **271** | **0.023333** | **0.433333** | **0.576305** | **51** | **0.174061** | **55** | **0.997833** | **0.838511** |
| 940 | fresh Cycle941-panel baseline | 309 | 271 | 0.023333 | 0.433333 | 0.579772 | 61 | 0.197411 | 65 | 0.997459 | 0.838713 |

Cycle941 removes 16 records (5.18%), ten chimeric records, and ten
uncontained records. Exact and >=90% recovery are unchanged. Mean best
one-record coverage falls by 0.003467 and k-mer recall by 0.000202, while
k-mer precision improves by 0.000374. The result is therefore a selected
Pareto trade, not a strict all-metric improvement.

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 941 | Arabidopsis seed1 | 47 | 40 | 0.020000 | 0.320000 | 0.438800 | 15 | 0.319149 | 16 | 0.995742 | 0.836745 |
| 941 | Arabidopsis seed2 | 53 | 45 | 0.020000 | 0.280000 | 0.488911 | 11 | 0.207547 | 11 | 0.998191 | 0.779257 |
| 941 | Arabidopsis seed3 | 46 | 39 | 0.060000 | 0.360000 | 0.520399 | 11 | 0.239130 | 14 | 0.997215 | 0.883179 |
| 941 | yeast seed1 | 49 | 49 | 0.040000 | 0.500000 | 0.619693 | 6 | 0.122449 | 6 | 0.997189 | 0.830953 |
| 941 | yeast seed2 | 48 | 48 | 0.000000 | 0.600000 | 0.724799 | 4 | 0.083333 | 4 | 0.998890 | 0.856816 |
| 941 | yeast seed3 | 50 | 50 | 0.000000 | 0.540000 | 0.665228 | 4 | 0.080000 | 4 | 0.999820 | 0.844304 |
| 941 | **aggregate** | **293** | **271** | **0.023333** | **0.433333** | **0.576305** | **51** | **0.174061** | **55** | **0.997833** | **0.838511** |

The cap activates only in the three Arabidopsis runs. The already compact
yeast outputs are byte-identical to Cycle940, which is the intended adaptive
behavior.

## Fresh all-tool comparison

All four tools were rerun on the regenerated Arabidopsis seed1 plus yeast
seed1 reads and evaluated with the same Cycle941 evaluator. External versions
are Trinity 2.15.2, rnaSPAdes/SPAdes 4.3.0, and RNA-Bloom 2.0.1.

| Cycle | tool | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 941 | Trinity 2.15.2 | 110 | 83 | 0.190000 | 0.610000 | 0.625243 | 45 | 0.409091 | 50 | 0.994312 | 0.959939 |
| 941 | RNA-Bloom 2.0.1 | 99 | 5* | 0.150000 | 0.600000 | 0.659229 | 25 | 0.252525 | 27 | 0.995234 | 0.943217 |
| 941 | rnaSPAdes 4.3.0 | 85 | 85 | 0.110000 | 0.560000 | 0.588635 | 22 | 0.258824 | 24 | 0.995224 | 0.945026 |
| 941 | **MinTx default** | **96** | **89** | **0.030000** | **0.410000** | **0.529246** | **21** | **0.218750** | **22** | **0.996458** | **0.833865** |

`*` RNA-Bloom's five parsed groups reflect its output-ID parser and are not a
biological five-gene call.

MinTx has the fewest absolute chimeric records, the lowest chimeric rate, and
the highest k-mer precision in this direct scope. It also emits fewer records
than Trinity and RNA-Bloom. However, all three external tools lead MinTx in
exact, >=90%, mean best one-record coverage, and k-mer recall. Cycle941 is
therefore not SOTA on the refreshed recovery benchmark.

## Resources and verification

Ten Arabidopsis seed1 release runs per version use the same source assembly and
reads. The selector output is deterministic. Timing and RSS differences at
this scale should be treated as measurement noise.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 940 | fresh-panel support baseline | 56 | 9.720 | 80,914,432 | `65efefad67179763bcbb86ebdadb6f432997c1be791ae42e4752f877f0ec8f30` |
| 941 | **priority-queue utility cap** | **47** | **9.715** | **79,181,824** | `f4957043fdab3d5f7421b90ed402f559e8ac95380333eb974e344cadef9a92fe` |

Verification completed:

- all 407 Rust tests pass, including atomic candidates, recall-feature guards,
  the minimum-gene/high-multiplicity no-op boundaries, and the utility cap;
- all 13 simulator and gene/isoform evaluator tests pass;
- priority-queue and exhaustive-scan implementations produce byte-identical
  FASTA and 227-column summary files on all six datasets;
- all four assemblers were freshly rerun for the direct comparison;
- ten final release runs produce one FASTA hash; and
- release build, `cargo fmt --check`, and `git diff --check` pass.

## Decision and next boundary

Promote the guarded 117% utility cap. It is a small but useful record/chimera
Pareto improvement with no exact or >=90% loss on the fresh six-run panel and
no material resource cost.

Do not continue tightening final pruning as the main optimization route.
Truth-free prototypes below this budget begin losing exact providers, and the
fresh all-tool rerun shows a much larger recovery deficit than the remaining
record-count problem. The next cycle should classify transcripts recovered by
Trinity or RNA-Bloom but missed by MinTx into terminal loss, internal gap,
wrong branch, and component split. It should then replace compatible partial
records with one evidence-supported continuous path. That operation can reduce
records and increase full recovery together; another global threshold cannot.

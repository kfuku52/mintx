# Cycle943: defer source-path compaction to the final budget

> Cycle944 terminology correction: the six-dataset and all-tool rows below
> used the explicit unitig-plus-standalone-stitch pipeline, so `MinTx default`
> should be read as `MinTx high-recall stitch`, not the option-free product
> default. The `exact full 1-record` column is `path_full_recall` (truth fully
> contained in one record), not strict output equality; Cycle944 reports both
> `path_exact_recall` and `path_full_recall` explicitly.

Cycle942 let every surviving pre-budget unit compete for the fixed final
record slots. A fresh candidate audit found that an older source-path
compaction still removed useful paths before that competition. Cycle943
disables this pre-compaction by default and lets the likelihood, continuous
cover rescue, and final evidence budget choose among the wider pool.

On the regenerated six-dataset Arabidopsis/yeast panel, Cycle943 keeps the
same 293 records and 271 gene groups while increasing exact full recovery from
7 to 8 transcripts and >=90% single-record recovery from 130 to 134. Mean
best single-record coverage rises by 0.009873, absolute chimeric and
uncontained counts each fall by three, and aggregate k-mer precision and
recall both improve.

## Failure diagnosis

The fresh Cycle942 all-tool comparison contained 36 transcripts for which at
least one external assembler reached 90% single-record coverage and MinTx did
not. The raw component-spanning diagnostic pool already contained a >=90%
candidate for six of them and a candidate better than the final MinTx output
for 15. Five of the six full candidates ranked first by raw proper-mate
support within their inferred MinTx gene, so weak support was not the main
reason they disappeared.

Broadly enabling raw candidates was rejected. The Arabidopsis diagnostic pool
had 1,554 chimeric records among 1,776 candidates, and the yeast pool had 256
among 404. Individual ablations also failed to give a safe default:

| Cycle | A1+Y1 ablation | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 943 | Cycle942 behavior | 96 | 0.030000 | 0.410000 | 0.529246 | 21 | 22 | 0.996189 | 0.836564 |
| 943 | proper paths/gene 20 | 96 | 0.030000 | 0.410000 | 0.535139 | 19 | 20 | 0.996462 | 0.834679 |
| 943 | terminal-signature compaction off | 96 | 0.030000 | 0.410000 | 0.537354 | 20 | 21 | 0.996472 | 0.837056 |
| 943 | **source-path pre-compaction off** | **96** | **0.030000** | **0.430000** | **0.547764** | **19** | **20** | **0.996755** | **0.837511** |

The source-path pass was introduced in Cycle934, when it directly reduced the
final record count. Since Cycle941, a later utility cap already fixes the dense
panel output near one record per gene. On current data the older pass filters
only two A1 records and one Y1 record, but it removes them before the low-
penalty reference and final utility pool are built. Disabling it therefore
changes which records fill the same final slots instead of expanding output.

The four transcript-level gains are all nonnegative replacements:

| Cycle | dataset | transcript | Cycle942 coverage | Cycle943 coverage | delta |
| ---: | --- | --- | ---: | ---: | ---: |
| 943 | Arabidopsis seed1 | `AT4G03450.1` | 0.048466 | 0.905291 | +0.856825 |
| 943 | Arabidopsis seed3 | `AT4G25880.5` | 0.433218 | 1.000000 | +0.566782 |
| 943 | Arabidopsis seed3 | `AT4G25880.1` | 0.389910 | 0.933354 | +0.543444 |
| 943 | yeast seed1 | `YMR172W_mRNA` | 0.000000 | 0.994907 | +0.994907 |

No transcript loses single-record coverage in the six-panel comparison.

## Implementation

The default for
`--component-spanning-final-source-path-min-novel-kmers` changes from `10` to
`0`. Zero already had a defined meaning: skip `compact_final_source_paths`.
Passing `10` explicitly reproduces Cycle942 source-path behavior. The pass and
its unit tests remain available for profiles that do not use a later budget.

The diagnostic FASTA written by `--component-spanning-candidates-out` is now
written after proper-mate scoring and adds these truth-free fields:

- `candidate_index`;
- `candidate_gene`;
- `proper_mate_support`;
- `proper_mate_unique_support`; and
- `proper_mate_fractional_support`.

This made it possible to distinguish candidate generation failures from
selection failures without hard-coding truth IDs into MinTx.

## Six-dataset result

All rows use the regenerated Cycle941 Ensembl Arabidopsis/yeast panel: 50
truth transcripts and 10,000 degraded 150 bp paired-end fragments per run.

| Cycle | selector | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 943 | **deferred source-path candidates** | **293** | **271** | **0.026667** | **0.446667** | **0.591057** | **44** | **0.150171** | **48** | **0.998222** | **0.845038** |
| 942 | source-path pre-compaction | 293 | 271 | 0.023333 | 0.433333 | 0.581184 | 47 | 0.160410 | 51 | 0.997942 | 0.844902 |

Cycle943 is a strict aggregate Pareto improvement over Cycle942. It improves
all reported assembly-quality metrics without adding a record or gene group.
Arabidopsis seed3 gives up 0.001073 k-mer recall while gaining one exact and
two >=90% full transcripts; the other five datasets have no headline loss,
and aggregate k-mer recall still rises by 0.000136.

| Cycle | dataset | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 943 | Arabidopsis seed1 | 47 | 40 | 0.020000 | 0.340000 | 0.455937 | 14 | 0.297872 | 15 | 0.995777 | 0.843523 |
| 943 | Arabidopsis seed2 | 53 | 45 | 0.020000 | 0.280000 | 0.517015 | 9 | 0.169811 | 9 | 0.998817 | 0.795036 |
| 943 | Arabidopsis seed3 | 46 | 39 | 0.080000 | 0.400000 | 0.543776 | 8 | 0.173913 | 11 | 0.998306 | 0.899091 |
| 943 | yeast seed1 | 49 | 49 | 0.040000 | 0.520000 | 0.639591 | 5 | 0.102041 | 5 | 0.997760 | 0.831429 |
| 943 | yeast seed2 | 48 | 48 | 0.000000 | 0.600000 | 0.724799 | 4 | 0.083333 | 4 | 0.998890 | 0.856816 |
| 943 | yeast seed3 | 50 | 50 | 0.000000 | 0.540000 | 0.665228 | 4 | 0.080000 | 4 | 0.999820 | 0.844304 |
| 943 | **aggregate** | **293** | **271** | **0.026667** | **0.446667** | **0.591057** | **44** | **0.150171** | **48** | **0.998222** | **0.845038** |

## Fresh all-tool comparison

The direct comparison uses regenerated Arabidopsis seed1 plus yeast seed1.
Cycle943 MinTx was freshly assembled and evaluated. Trinity 2.15.2,
rnaSPAdes/SPAdes 4.3.0, and RNA-Bloom 2.0.1 are the fresh Cycle941 assemblies
on the same unchanged reads and truth.

| Cycle | tool | records | gene groups | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 943 | Trinity 2.15.2 | 110 | 83 | 0.190000 | 0.610000 | 0.625243 | 45 | 0.409091 | 50 | 0.994312 | 0.959939 |
| 943 | RNA-Bloom 2.0.1 | 99 | 5* | 0.150000 | 0.600000 | 0.659229 | 25 | 0.252525 | 27 | 0.995234 | 0.943217 |
| 943 | rnaSPAdes 4.3.0 | 85 | 85 | 0.110000 | 0.560000 | 0.588635 | 22 | 0.258824 | 24 | 0.995224 | 0.945026 |
| 943 | **MinTx default** | **96** | **89** | **0.030000** | **0.430000** | **0.547764** | **19** | **0.197917** | **20** | **0.996755** | **0.837511** |

`*` RNA-Bloom's five parsed groups are an output-ID parser limitation.

MinTx continues to emit fewer records than Trinity and RNA-Bloom and has the
lowest absolute and relative chimeric burden in this scope. Cycle943 narrows
the full-recall gap, but all three external tools still lead exact, >=90%,
mean coverage, and k-mer recall. Output count is no longer the direct SOTA
blocker; generating and recognizing additional continuous full paths is.

## Validation and resources

The source-path change is byte-identical on all four available GENCODE
human/mouse diagnostic inputs and both 192-isoform seed59 inputs. Those runs do
not contain an active same-source-path compaction group under the current ID
and complexity guards, so the selected default is a no-op outside the three
improved six-panel datasets observed above.

Ten interleaved Arabidopsis seed1 runs compare explicit Cycle942 behavior
(`min-novel-kmers=10`) with the option-free Cycle943 default in the same
release binary. Both modes are deterministic.

| Cycle | mode | records | median seconds | median peak RSS bytes | deterministic SHA-256 |
| ---: | --- | ---: | ---: | ---: | --- |
| 942 | explicit source-path pre-compaction | 47 | 9.685 | 81,078,272 | `5a38807500ac2b2e15e12465fb395270fd775e6483e7145b948c8c0048c42201` |
| 943 | **deferred source-path candidates** | **47** | **9.590** | **81,219,584** | `f76f89401bd2c07a4327a9e101a96af8353675c77bc9fb23f05c112c0cb14eea` |

The 1.0% time reduction and 0.17% RSS increase are within small-run noise. The
change has no material resource cost.

Verification completed:

- all 408 Rust tests pass, including the new diagnostic-header test;
- all 14 simulator, continuous-full, and gene/isoform evaluator tests pass;
- all six option-free FASTAs match the explicit selected prototype byte for
  byte;
- all ten outputs in each resource mode have one deterministic hash;
- the release build succeeds; and
- `cargo fmt --check` and `git diff --check` pass.

## Decision and next boundary

Promote deferred source-path candidate selection as the Cycle943 default. It
is the first recent cycle to improve exact and >=90% full recovery while also
reducing artifacts at an unchanged near-one-record-per-gene output size.

The raw audit still has two actionable boundaries. First, two additional
>=90% raw candidates remain unselected, so the final selector can still be
improved without new graph paths. Second, 30 of the 36 external-only full
transcripts have no >=90% raw MinTx candidate and require upstream terminal
extension, bridge materialization, or branch resolution rather than another
global output threshold.

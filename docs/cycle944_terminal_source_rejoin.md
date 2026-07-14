# Cycle944: post-selection terminal source rejoin

Cycle944 targets a narrow partial-to-full failure that survived the Cycle943
final selector. Some selected proper-mate paths ended at an exact k-mer
boundary even though one unused source record from the same inferred gene
continued that terminal and increased ordered proper-pair support.

The new opt-in pass runs after all final selection and evidence budgeting. It
replaces a selected record in place rather than adding another record, so it
cannot increase record or gene-group counts. The pass is intentionally not
part of the product `mintx assemble` default: the explicit high-recall stitch
pipeline on which it operates remains slower and lower-quality overall than
the current integrated continuous-full default on the seed1 comparison.

## Metric naming correction

Earlier cycle tables called `path_full_recall` "exact full 1-record". That
metric means that the full truth sequence is contained within one assembly
record; the record may have additional sequence. Cycle944 separates it from
strict output equality:

- `exact sequence`: `path_exact_recall`, requiring an output record equal to
  the truth sequence or its reverse complement;
- `full 1-record`: `path_full_recall`, requiring the full truth sequence to be
  contained in one output record;
- `full+contained`: at least 90% union interval coverage, or a truth sequence
  contained in one output record;
- `>=90% single-record`: at least 90% truth interval coverage by the best one
  truth-contained output record; and
- `mean best 1-record`: mean of that best-record interval coverage.

The Cycle939-Cycle943 rows labelled `MinTx default` used the explicit
unitig-plus-standalone-stitch pipeline. They should be read as `MinTx
high-recall stitch`, not as an option-free `mintx assemble` run. The current
product default uses `primary_output_mode=continuous-full` and
`component_preset=degraded-recall-full-chase-noisy`; `MinTx precise` uses
`component_preset=degraded-recall`.

## Failure diagnosis

On fresh Arabidopsis seed1 and yeast seed1 runs, external tools recovered 34
transcripts at >=90% single-record coverage that Cycle943 did not. The raw
MinTx candidate pool already had a >=90% record for only four, while 21 had
missing sequence at both terminals. This made broad selector relaxation a
poor target and pointed instead to terminal materialization.

A broad pre-selector source-overlap prototype was rejected. It changed which
records entered the final selector and reduced Arabidopsis mean coverage. The
retained design inspects only records that have already survived proper-mate
selection and the final budget.

## Implementation

`--component-spanning-terminal-source-rejoin` performs these truth-free steps:

1. Index original source records by `(component, gene)`.
2. Inspect only final records marked
   `component_spanning_proper_mate_selected=1`.
3. Exclude sources already present in `proper_mate_source_path`.
4. Materialize a one-source prefix or suffix rejoin only at an exact `k`-base
   overlap, in either source orientation.
5. Rescore the small rejoin candidate set against ordered paired reads.
6. Replace the parent only when raw proper-mate support rises by at least
   `--component-spanning-terminal-source-rejoin-min-support-gain`, default 5.

The pass requires `--component-spanning-read-unitigs`,
`--component-spanning-singleton-terminal-walk`, and
`--component-spanning-proper-mate-selection`. It records replacement count,
prefix/suffix bases, source path, parent support, and replacement support in
the FASTA and stitch summary.

The evaluated stitch command adds the following options to the fixed source,
left-read, right-read, output, detail, and summary paths:

```text
mintx stitch \
  --component-spanning-candidates-out candidates.fa \
  --component-spanning-read-unitigs \
  --component-spanning-singleton-terminal-walk \
  --component-spanning-proper-mate-selection \
  --component-spanning-terminal-source-rejoin
```

## Six-seed result

The fixed generalization panel contains 50 truth transcripts and 10,000
degraded 150 bp paired-end fragments per run, with fragment mean 260, base
error 0.003, exponential 3-prime degradation strength 3, Arabidopsis and
yeast references, and seeds 1-3. Cycle943 and Cycle944 use identical source
FASTA files and all settings except the new post-selection pass.

| Cycle | mode | records | gene groups | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 943 | high-recall stitch control | 293 | 271 | 0.010000 | 0.026667 | 0.453333 | 0.446667 | 0.585844 | 0.591057 | 44 | 0.150171 | 48 | 0.998228 | 0.845033 |
| 944 | **terminal source rejoin** | **293** | **271** | **0.010000** | **0.026667** | **0.456667** | **0.456667** | **0.586071** | **0.592293** | **44** | **0.150171** | **48** | **0.998229** | **0.845341** |

Five replacements convert three additional transcripts to >=90% best-record
coverage. Exact sequence and full 1-record recovery remain unchanged; one
additional transcript enters the full+contained union. No run loses a
headline quality metric, and record, group, chimeric, and uncontained counts
are unchanged.

| Cycle | dataset | replacements | prefix bases | suffix bases | >=90% delta | mean best delta | chimeric delta | uncontained delta |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 944 | Arabidopsis seed1 | 0 | 0 | 0 | 0.000000 | 0.000000 | 0 | 0 |
| 944 | Arabidopsis seed2 | 2 | 296 | 237 | +0.020000 | +0.002880 | 0 | 0 |
| 944 | Arabidopsis seed3 | 2 | 0 | 1,092 | +0.020000 | +0.003173 | 0 | 0 |
| 944 | yeast seed1 | 1 | 97 | 0 | +0.020000 | +0.001361 | 0 | 0 |
| 944 | yeast seed2 | 0 | 0 | 0 | 0.000000 | 0.000000 | 0 | 0 |
| 944 | yeast seed3 | 0 | 0 | 0 | 0.000000 | 0.000000 | 0 | 0 |

Accepted raw support gains are 5, 6, 8, 12, and 24 pairs. The threshold of 5
therefore retains every observed gain while rejecting marginal support
changes found during the prototype sweep.

## Correctly labelled tool comparison

The comparison aggregates current-binary Arabidopsis seed1 and yeast seed1.
`MinTx default` is a direct `mintx assemble` run with the product-default
continuous-full output and noisy full-chase component profile. `MinTx precise`
changes only the component preset to `degraded-recall`. `MinTx high-recall
stitch` is the explicit two-stage source-plus-stitch pipeline with the Cycle944
rejoin. All MinTx rows explicitly use the shared low-RAM `--counter bucket`
backend and the simulated-input orientation flag `--revcomp-right`; the
`default` label refers to the product-default output and algorithm profile,
not to a literally option-free command. External assemblies are fresh runs on
the same reads and truth.

| Cycle | tool | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 944 | MinTx default | 0.100000 | 0.100000 | 0.480000 | 0.450000 | 0.725190 | 0.705279 | **1.000000** | 0.838144 |
| 944 | **MinTx precise** | 0.090000 | 0.090000 | 0.480000 | 0.440000 | **0.733828** | **0.710203** | **1.000000** | 0.817235 |
| 944 | MinTx high-recall stitch | 0.020000 | 0.030000 | 0.440000 | 0.440000 | 0.550974 | 0.548444 | 0.996771 | 0.838400 |
| 944 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | 0.995223 | 0.945043 |
| 944 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | **0.600000** | 0.566114 | 0.615458 | 0.994067 | **0.959734** |
| 944 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | **0.610000** | 0.590000 | 0.636585 | 0.649229 | 0.995733 | 0.942979 |

| Cycle | tool | records | gene groups | chimeric | chimeric rate | uncontained | total seconds | max RSS MB |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 944 | **MinTx default** | 117 | 99 | 11 | 0.094017 | 11 | 2.790 | 54.1 |
| 944 | **MinTx precise** | 110 | 96 | **5** | **0.045455** | **5** | **2.720** | **48.1** |
| 944 | MinTx high-recall stitch | 96 | 89 | 19 | 0.197917 | 20 | 15.680 | 82.8 |
| 944 | rnaSPAdes 4.3.0 | **85** | 85 | 22 | 0.258824 | 24 | 8.324 | 115.1 |
| 944 | Trinity 2.15.2 | 110 | 83 | 46 | 0.418182 | 51 | 364.518 | 659.3 |
| 944 | RNA-Bloom 2.0.1 | 99 | 5* | 26 | 0.262626 | 28 | 15.506 | 1,391.6 |

`*` RNA-Bloom's five parsed groups are an output-ID parser limitation. Times
are the sum of the two datasets and RSS is the larger dataset peak. The
high-recall stitch time includes both source assembly and standalone stitch.

The actual MinTx default and precise profiles are on the speed/RAM/artifact
Pareto front and lead mean coverage, but still trail external tools in
continuous full recovery and k-mer recall. The experimental high-recall
stitch is not a replacement for either product profile: it is slower, has
lower mean coverage, and has more artifacts despite emitting fewer records.

## Resource cost and validation

Single release runs of the six fixed stitch inputs show the cost of rescoring
the terminal variants. Five of six enabled runs are slower and five use more
RSS; the opposite Arabidopsis seed1 movement is run noise.

| Cycle | stitch mode | mean seconds | mean peak RSS MB | maximum peak RSS MB |
| ---: | --- | ---: | ---: | ---: |
| 943 | control | 6.423 | 67.6 | 82.6 |
| 944 | terminal source rejoin | 6.723 | 70.5 | 82.8 |

The average cost is about 4.7% time and 4.2% RSS. That trade is acceptable for
an explicit full-recovery experiment but not strong enough for default
promotion.

Validation completed:

- all 409 Rust tests pass;
- the new source-rejoin unit test passes;
- all six release outputs reproduce the selected prototype behavior;
- the three no-op runs are byte-identical to the Cycle943 control;
- seed1 source FASTAs regenerated by the final binary match the fixed panel
  hashes;
- the release build succeeds; and
- `cargo fmt --check` and `git diff --check` pass.

## Decision and next boundary

Keep terminal source rejoin as an experimental opt-in. It proves that
post-selection, read-supported terminal completion can convert partials
without increasing records or artifacts, and it generalizes beyond the seed
used to diagnose it. It does not make the explicit stitch pipeline globally
competitive with the product default.

The next cycle should move the same evidence principle onto the integrated
continuous-full output without enabling the expensive full diagnostic pool.
Priority remains candidate generation: most external-only full transcripts
have no >=90% raw MinTx candidate, and 21 of 34 diagnosed misses lack both
terminals.

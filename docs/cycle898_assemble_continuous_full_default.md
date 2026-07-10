# Cycle898: integrate continuous-full into assemble

Cycle897 made Trinity-level continuous recovery the `mintx stitch` default.
Cycle898 connects that implementation to the ordinary `mintx assemble`
command, so a separate post-processing invocation is no longer required.

## Implementation

`--primary-output-mode` now has three explicit surfaces:

- `continuous-full` (default): build gene/isoform-labelled unitig fragments,
  materialize exact-overlap and read-thread paths, complete bounded terminals,
  and retain three residual isoform paths per group.
- `unitigs`: preserve the earlier raw fragment output.
- `component-paths`: preserve the component path-inference output.

The integrated stage calls the Rust stitch implementation directly. It writes
the final FASTA atomically through an adjacent temporary file and emits
`OUTPUT.fa.stitch.detail.tsv` and `OUTPUT.fa.stitch.summary.tsv`. The report now
includes `phase_continuous_full_ms` and reports final rather than intermediate
record, base, N50, and maximum-length statistics.

The default noisy component preset historically overwrites `--min-count` from
four to two. That lower threshold produces spurious short graph fragments and
breaks continuous path selection on this panel. In continuous-full mode only,
the requested CLI threshold is restored after applying the other noisy/risky
preset controls. Thus the ordinary default uses solid count four while keeping
the aggressive read-thread and support-one terminal recovery. Explicit
`unitigs` and `component-paths` modes retain their previous noisy-preset
behavior, including solid count two.

## End-to-end verification

Both development seeds were assembled from reads with no
`--primary-output-mode` option. Each final FASTA is byte-identical to the
corresponding Cycle897 two-command result:

```text
mintx assemble -1 READ1.fq -2 READ2.fq -o OUTPUT.fa
```

The fully untuned command above was additionally run for seed773 and is
byte-identical to the measured `-k 25 -m 4 -l 80` output. The noisy preset
supplies the effective 80-base fragment floor while continuous-full restores
the requested/default solid count of four.

| Cycle | seed | source fragments | final records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | uncontained |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 898 | 773 | 53 | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 |
| 898 | 7 | 54 | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0 |

K-mer precision and recall are `1.000` for both seeds. The final report has 24
records and the exact truth base total for each seed. No temporary continuous
FASTA remains after a successful run.

The parser-aware gene/isoform evaluator also reports eight output gene groups,
24 isoforms, `1.000` transcript-call recall, `1.000` group purity, `1.000`
same-gene pair recall/precision, and zero merge, split, and overcall rates for
each seed.

## Tool comparison

The panel contains two seeds and 48 truth isoforms. Other-tool rows are the
locked Cycle870 reruns.

| Cycle | tool/mode | mean records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 898 | MinTx assemble default | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0.295 | 14,397,440 |
| 897 | MinTx split assemble + stitch | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0.326 | 10,895,360 |
| 870 | Trinity | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 44.862 | 659,087,360 |
| 870 | TransLiG | 22 | 0.896 | 0.896 | 0.896 | 0.022 | 0.769 | 30,949,376 |
| 870 | rnaSPAdes | 13.5 | 0.458 | 0.542 | 0.541 | 0.033 | 1.499 | 81,264,640 |
| 870 | RNA-Bloom | 23.5 | 0.396 | 0.875 | 0.920 | 0.043 | 5.378 | 887,169,024 |

Integrated MinTx is `152.1x` faster than Trinity, `5.08x` faster than
rnaSPAdes, and `2.61x` faster than TransLiG. Peak RSS is `45.8x` below Trinity,
`5.64x` below rnaSPAdes, and `2.15x` below TransLiG.

Integration removes process startup and reduces elapsed time by about 9.5%.
Peak RSS rises by 3.50 MB because assembly and stitch allocations coexist near
the stage boundary. It remains the lowest-RAM tool in the comparison; an
explicit early-drop optimization is left for a later resource cycle.

## Compatibility checks

An explicit `--primary-output-mode unitigs` run still applies the noisy preset,
reports solid count two, emits 48 raw records for seed773, creates no stitch
sidecars, and records zero continuous-full milliseconds. The explicit
component-path mode also completes independently.

## Decision

The three requested Trinity-level metrics are now reached by the normal MinTx
assembly command on the development panel, with zero chimeric output and large
speed/RAM margins. This closes the command-integration gap, but not the
generalization claim. Cycle899 onward must lock the implementation and test
independent sequencing-error, coverage, read-length, expression-skew, and
species panels before calling the result generalized SOTA.

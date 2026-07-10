# Cycle897: default continuous-full stitch preset

Cycle896 matched Trinity on the three requested continuous-transcript metrics,
but only through an explicit collection of `mintx stitch` flags. Cycle897
packages that locked configuration as the default stitch behavior.

## Implementation

`mintx stitch` now accepts `--stitch-preset` with three values:

- `continuous-full` (default): exact-overlap paths, read-thread connectors,
  bounded terminal consensus, residual path selection, and paths-only output.
- `manual`: preserve every individual stitch option supplied by the caller.
- `legacy-pack`: retain the earlier N-separated pack behavior and disable all
  continuous-path materialization stages.

The benchmark runner explicitly selects `manual`, so historical sweeps do not
silently inherit a changing product default. The stitch summary records the
effective preset as its first field.

The default preset locks the Cycle896 parameters: three exact paths, twelve
read-thread candidates, 25-base read anchors, support two, connectors up to
100 bases, terminal completion up to four bases with support one, and three
residual output paths per gene-like group.

## Default-command verification

The following shape was tested with the release binary for both development
seeds; no path-materialization option was supplied:

```text
mintx stitch --assembly SOURCE.fa --left READ1.fq --right READ2.fq \
  --out OUTPUT.fa --detail-out DETAIL.tsv --summary-out SUMMARY.tsv
```

Both summaries report `stitch_preset=continuous-full`, 24 selected output
records, and all five continuous-path stages enabled. Debug and release output
FASTA files are byte-identical for each seed.

## Tool comparison

The panel contains two seeds and 48 truth isoforms. Cycle897 uses the ordinary
`mintx stitch` default. Other-tool rows are the locked Cycle870 reruns.

| Cycle | tool/mode | mean records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric | seconds | peak RSS bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 897 | MinTx default stitch | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 0.326 | 10,895,360 |
| 870 | Trinity | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 44.862 | 659,087,360 |
| 870 | TransLiG | 22 | 0.896 | 0.896 | 0.896 | 0.022 | 0.769 | 30,949,376 |
| 870 | rnaSPAdes | 13.5 | 0.458 | 0.542 | 0.541 | 0.033 | 1.499 | 81,264,640 |
| 870 | RNA-Bloom | 23.5 | 0.396 | 0.875 | 0.920 | 0.043 | 5.378 | 887,169,024 |

Cycle897 is `137.6x` faster than Trinity and uses `60.5x` less peak RAM on
this panel. It also remains `4.60x` faster than rnaSPAdes and `2.36x` faster
than TransLiG.

## Safety and reproducibility

Each seed produces exactly 24 records. All 48 output records are wholly
contained in one truth transcript. Uncontained, multi-gene, and chimeric
records are zero. K-mer precision and recall are both `1.000`.

Release stitch time is the median after warm-up: `0.22 s` for both seeds. The
largest observed stitch RSS is `8,761,344` bytes; total pipeline RSS is the
larger assembly-stage value, `10,895,360` bytes. One cold seed773 measurement
was `1.07 s`; it was excluded by the same warm-up/median policy used in prior
resource cycles.

## Decision

The Trinity-level configuration is now the `stitch` command default, not yet
the complete `mintx assemble` default. Cycle898 will connect the stage to the
normal assembly command and retain a base-output escape hatch. Generalization
claims remain blocked until independent error, coverage, read-length, and
species holdouts pass.

# Cycle773 Gene/Isoform All-Tool Benchmark

Cycle773 reran the Cycle772 gene/isoform call benchmark with the usual external
tool set restored:

- MinTx default
- MinTx precise
- rnaSPAdes 4.3.0
- Trinity 2.15.2
- RNA-Bloom 2.0.1
- TransLiG 1.3 container

The previous Cycle772 run selected these tools, but Trinity, rnaSPAdes, and
RNA-Bloom were reported as missing because the `mintx-bench` conda environment
was not on `PATH`. The binaries were present under
`/opt/benchmark/user/miniforge3/envs/mintx-bench/bin`, so this cycle explicitly ran the
comparison with that directory at the front of `PATH` and `CONDA_PREFIX` set to
the same environment.

## Dataset

```bash
./target/debug/mintx simulate \
  -o work/cycle773_gene_isoform_compare_all_tools/data/isoform \
  --model isoform \
  --genes 8 \
  --isoforms-per-gene 3 \
  --exons-per-gene 5 \
  --exon-len-min 100 \
  --exon-len-max 180 \
  --fragments 6000 \
  --read-len 100 \
  --frag-mean 240 \
  --expression-model geometric \
  --expression-dynamic-range 8 \
  --seed 773
```

This produced 24 truth transcripts from 8 genes.

## Command

```bash
CONDA_PREFIX=/opt/benchmark/user/miniforge3/envs/mintx-bench \
PATH=/opt/benchmark/user/miniforge3/envs/mintx-bench/bin:$PATH \
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle773_gene_isoform_compare_all_tools/run \
  --left work/cycle773_gene_isoform_compare_all_tools/data/isoform_1.fq \
  --right work/cycle773_gene_isoform_compare_all_tools/data/isoform_2.fq \
  --truth work/cycle773_gene_isoform_compare_all_tools/data/isoform.transcripts.fa \
  --mintx-bin ./target/debug/mintx \
  --translig-bin bench/run_translig_container.sh \
  --k 25 \
  --min-count 2 \
  --min-len 120 \
  --threads 2
```

## Results

Summary table:

| Tool | Status | Sec | Peak RSS | Records | Full | Full+contained | Partial/full | Chimeric | Gene purity | Gene merge | Gene split | Gene recall | Isoform recall | Complete multi-iso gene | Mean best iso frac | ID parser |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| mintx | ok | 0.663 | 15.5 MB | 48 | 0.125 | 0.125 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.792 | 0.000 | 0.333 | mintx |
| mintx_precise | ok | 0.652 | 15.7 MB | 16 | 0.000 | 0.000 | 0.708 | 0.000 | 1.000 | 0.000 | 0.375 | 1.000 | 0.500 | 0.000 | 0.333 | mintx |
| rnaspades | ok | 1.331 | 75.7 MB | 12 | 0.500 | 0.500 | 0.500 | 0.000 | 1.000 | 0.000 | 0.500 | 1.000 | 0.500 | 0.000 | 0.333 | record |
| trinity | ok | 44.043 | 628.7 MB | 24 | 1.000 | 1.000 | 1.000 | 0.000 | 1.000 | 0.000 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 | trinity |
| rnabloom | ok | 5.534 | 933.6 MB | 24 | 0.917 | 0.917 | 0.958 | 0.042 | 1.000 | 0.000 | 1.000 | 1.000 | 1.000 | 0.000 | 0.333 | record |
| translig | ok | 0.703 | 29.4 MB | 21 | 0.875 | 0.875 | 0.875 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.000 | 0.333 | record |

## Interpretation

All six tools ran successfully in this cycle.

On this small isoform simulation, Trinity is the only tool that perfectly
recovers all transcript isoforms as full records and preserves the truth gene
grouping (`gene_split=0.000`, complete multi-isoform gene recall `1.000`).

MinTx default still has the expected low time/RSS profile and recovers every
truth transcript at least partially (`partial/full=1.000`) with no chimeric
records in this run, but the full-record conversion remains weak
(`full=0.125`). Its current `MinTx_c*_g*_i*` grouping is pure but over-split:
each emitted group maps to one truth gene, yet truth genes are spread across
multiple output groups (`gene_split=1.000`).

RNA-Bloom and TransLiG recover many more full transcripts than MinTx here, but
RNA-Bloom uses much more memory and has a non-zero chimeric rate in this run.
TransLiG is close to MinTx in runtime and low memory on this tiny input, while
showing higher full recall.

rnaSPAdes is faster than Trinity and uses less memory, but its full recall and
isoform call recall are both `0.500` on this specific simulation.

## Verification

```bash
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
```

The comparison output is
`work/cycle773_gene_isoform_compare_all_tools/run/summary.tsv`.

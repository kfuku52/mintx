# Cycle772 gene/isoform call benchmark

Cycle772 adds a truth-based evaluator for whether assembler output IDs call
gene-like groups and isoform-like records correctly, then runs a small
simulation comparison including TransLiG.

## Implementation

New script:

```text
bench/evaluate_gene_isoform_calls.py
```

It assigns each assembly record to the best truth transcript by canonical k-mer
support, then evaluates the output ID structure:

- MinTx IDs: `MinTx_c*_g*_i*`
- Trinity IDs: `*_g*_i*`
- other tools, including rnaSPAdes, RNA-Bloom, and TransLiG: record-level group
  fallback when no gene/isoform ID grammar is available

Metrics added to `bench/compare.py` summary rows use the
`eval_gene_isoform_*` prefix. Key fields are:

- `output_gene_group_purity`: assigned output gene groups containing only one
  truth gene
- `output_gene_group_merge_rate`: assigned output gene groups mixing multiple
  truth genes
- `truth_gene_split_rate`: called truth genes split across multiple output gene
  groups
- `called_truth_gene_recall`: truth genes with at least one assigned output
  record
- `called_truth_transcript_recall`: truth transcripts with at least one assigned
  output record
- `multi_isoform_gene_mean_best_isoform_fraction`: for multi-isoform truth
  genes, the best fraction of isoforms recovered inside one pure output group

## TransLiG container

The existing TransLiG container recipe needed two portability fixes for the
current Docker/Linux environment:

- replace old bundled `config.guess` and `config.sub` before `configure`
- pass `boost_cv_lib_version=1_74` for Debian bookworm Boost detection
- make the extracted TransLiG tree world-readable/executable because the wrapper
  runs containers as the host user

## Benchmark

Dataset:

```text
mintx simulate \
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
  --seed 772
```

Truth: 24 transcripts from 8 genes.

Compare command:

```text
python3 bench/compare.py \
  --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig \
  --outdir work/cycle772_gene_isoform_compare/run_final \
  --left work/cycle772_gene_isoform_compare/data/isoform_1.fq \
  --right work/cycle772_gene_isoform_compare/data/isoform_2.fq \
  --truth work/cycle772_gene_isoform_compare/data/isoform.transcripts.fa \
  --mintx-bin ./target/debug/mintx \
  --translig-bin bench/run_translig_container.sh \
  --k 25 \
  --min-count 2 \
  --min-len 120 \
  --threads 2
```

## Results

Cycle772 small isoform benchmark:

| Tool | Status | Sec | Peak RSS | Records | Full recall | Full+contained | Partial/full | Chimeric | Gene group purity | Gene merge | Gene split | Gene call recall | Isoform call recall | Mean best isoform fraction | ID parser |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mintx | ok | 0.680 | 15.6 MB | 48 | 0.375 | 0.000 | 1.000 | 0.000 | 1.000 | 0.000 | 1.000 | 1.000 | 0.833 | 0.333 | mintx |
| mintx_precise | ok | 0.678 | 15.3 MB | 26 | 0.167 | 0.000 | 0.750 | 0.000 | 1.000 | 0.000 | 0.857 | 0.875 | 0.667 | 0.292 | mintx |
| rnaspades | missing | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| trinity | missing | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| rnabloom | missing | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| translig | ok | 0.748 | 29.4 MB | 21 | 0.833 | 0.500 | 0.833 | 0.048 | 1.000 | 0.000 | 1.000 | 1.000 | 0.875 | 0.333 | record |

Summary path:

```text
work/cycle772_gene_isoform_compare/run_final/summary.tsv
```

## Interpretation

On this small isoform simulation, TransLiG recovers more full/contained
transcripts than MinTx, but emits one chimeric/uncontained signal by the existing
path-chimeric metric. MinTx default recovers all genes and all transcripts at
least partially with no chimeric records, but its gene-like grouping still splits
every called truth gene across multiple output `g` groups. That means the current
`g` logic is pure but too fragmented on this dataset.

rnaSPAdes, Trinity, and RNA-Bloom were included in the selected comparison set,
but their executables were not installed in this environment, so their rows are
reported as `missing`.

## Verification

Commands run:

```text
python3 -m py_compile bench/compare.py bench/evaluate_gene_isoform_calls.py \
  bench/test_evaluate_gene_isoform_calls.py bench/test_compare_translig.py
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_compare_translig
cargo build
docker build -t mintx-translig:1.3 bench/containers/translig
python3 bench/compare.py ... --tools mintx,mintx_precise,rnaspades,trinity,rnabloom,translig
```

Results:

- Python compile: passed
- Python unit tests: 5 passed
- `cargo build`: passed
- TransLiG container build: passed after portability fixes
- final compare summary: MinTx default, MinTx precise, and TransLiG completed;
  rnaSPAdes, Trinity, and RNA-Bloom were missing

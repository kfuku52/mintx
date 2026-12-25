# Representative selection on six eukaryotes

[`--representative-grouping distinct`](v3.md#distinct-grouping) changes which paths share a group.
Standard grouping remains the assembly default. Both Coding rows below used the original coding rules, which can retain multiple members per group. Reproduce them with [`mintx select --coding-map`](v3.md#coding-enriched-catalogs) and `--no-protein-filter`. The original seven-column ranking ends in `reason`.

Today `--coding-map` [filters proteins by default](v3.md#protein-filtering) and appends `protein_witness` to the ranking. Match `--genetic-code` and `--orf-starts` to assembly when filtering proteins. The [follow-up comparison](protein_selection.md) labels the default without counts `protein` and the mode with an explicit full short-read `--fragment-counts` table `supported`.

## Results at 5 million pairs per species

| Catalog | Records | Matches | Loss | F1 90 | F1 95 | C | D | Candidate chimeras |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Full | 229,861 | 18,907 | 0% | 11.11% | 5.89% | 68.80% | 28.40% | 0.4275% |
| Standard representatives | 164,944 | 16,481 | 12.83% | 12.22% | 6.38% | 68.40% | 3.20% | 0.3646% |
| Distinct representatives | 171,004 | 16,788 | 11.21% | 12.15% | 6.33% | 68.53% | 6.40% | 0.3872% |
| Coding with standard groups | 130,855 | 17,921 | 5.21% | 15.13% | 8.02% | 68.53% | 14.27% | 0.5024% |
| Coding with distinct groups | 133,805 | 18,015 | 4.72% | 15.01% | 7.95% | 68.53% | 15.47% | 0.5142% |
| Length ≥500 nt only | 155,182 | 18,748 | 0.84% | 14.34% | 7.65% | 68.13% | 28.27% | 0.5677% |
| Screened representatives only | 111,068 | 16,403 | 13.24% | 15.39% | 8.06% | 68.13% | 3.20% | 0.4681% |

Provisional goals were F1 90 ≥14%, loss ≤6%, C ≥68.4%, candidate chimeras ≤0.50% and added wall time ≤20%.
Distinct grouping added 307 representative matches but lowered mean F1 and doubled D.
For coding selection, candidate chimeras averaged 0.5024% (above 0.50% goal) with standard groups and 0.5142% with distinct groups.

- **Complete markers** fell by one each in rice, *Chlamydomonas* and *Tetrahymena* for standard representatives versus full. Distinct representatives lost one each in the latter two. Both coding catalogs lost two in *Dictyostelium* only. Isoforms and redundancy can raise D. Matches and markers cannot establish gene identity or genomic duplication.
- **Short queries** (<500 nt) yielded 161 matches in full, 148 for representatives and 71 for coding under either grouping. Coding with standard groups dropped 52,930 short transcripts with unique fragment support.
- **Screened** keeps only standard representatives passing the coding filter. Rescuing 19,787 other members added 1,518 matches.
- **Nested samples** of 1 million pairs used the targets from 5 million pairs. Coding with standard groups gave 10.15% F1 90 and 4.87% loss. C fell from 45.20% to 44.13%.

We explored coding rules on rice, *Chlamydomonas* and *Tetrahymena*. Applying them unchanged to the other three benchmark species gave 11.98% F1 90 and 7.43% loss with standard groups. This comparison lacks independent species validation.

On the first three alone, `--extend-orfs` added 11 matches to full outputs and four to representatives. Separately, adding all 667,834 rejected `--filtered` walks to the alignment graphs would add 11 matches (5, 0 and 6).

## Protocol and commands

MinTx 0.6.0 (baseline `ed8cc92c`, `cargo build --release --locked`) ran on macOS, Apple M2 Max, with four threads. Sample digests matched [Phase 1](phase1_completeness.md) at seed 20261221. References for *Chlamydomonas*, *Salpingoeca* and *Emiliania* remain exploratory.

The commands below reproduce the historical coding mode with the current CLI. Set `scratch` to an existing directory and `code` to 6 for *Tetrahymena* or 1 for the other species. Use that code for assembly and completeness, with `--orf-starts atg` for every assembly. The coding opt-out reads ORF lengths directly from the map and rejects translation and fragment-count flags. Repeat in a separate directory with `--representative-grouping distinct` added to assembly.

```sh
mintx assemble --threads 4 --organism eukaryote --high-depth auto \
  --fragment-storage auto --genetic-code "$code" --orf-starts atg \
  -1 reads_1.fq.gz -2 reads_2.fq.gz -o full.fa --representatives rep.fa \
  --representative-map map.tsv --component-confidence confidence.tsv \
  --report report.tsv --scratch-dir "$scratch"
mintx select --transcripts full.fa --support confidence.tsv \
  --coding-map map.tsv --no-protein-filter --ranking ranking.tsv -o coding.fa
python3 bench/representative_audit.py --paf full.rna.paf \
  --eligible eligible.json --map map.tsv --output audit.json
```

The `standard1` control used table 1 for *Tetrahymena* assembly and grouping, then 6 for completeness. Its full FASTA matched the frozen hash. The other five species matched frozen hashes for both full and representative FASTAs. Replay reproduced standard grouping and full outputs byte for byte.

[Per-FASTA results and hashes](evidence/representative_selection.tsv) use Phase 1 minimap2 2.31 RNA and genome settings. We restricted PAFs to queries matching full FASTA IDs and sequences exactly. Expressed nuclear targets (Salmon TPM ≥1) stayed fixed. One-to-one matches require ≥95% identity over ≥100 bp and ≥90% or ≥95% coverage of both sequences. F1 (%) = 200 × matches / (records + targets).

Counts sum across species. Loss = 1 − summed 90% matches / summed full matches. Other percentages average species equally, including chimera candidates from split genome alignments. MinTx scored each FASTA against the same 125-marker `eukaryota_odb12.2` archive. C counts complete markers including duplicates and D counts duplicated markers, both as percentages of all 125. These native estimates are separate from official BUSCO scoring.

## Group diagnostics and cost

The [audit CLI](../bench/representative_audit.py) uses full RNA alignments including secondary hits and a JSON array of eligible IDs. An independent script checked selected IDs. The [group table](evidence/representative_groups.tsv) labels standard runs `base`.

- `upper` uses reference alignments to maximize matches with at most one member per group. This bound is diagnostic only. Standard groups allow 17,400 matches, leaving 1,507 that reselection alone cannot recover. Distinct groups allow 17,551.
- Standard-only `contained`, `across_groups` and `among_reps` count strict contiguous substrings including reverse complements (952, 93 and 50). PAF containment compares target intervals.
- The original coding selection ignored `UniqueFragments`. Default `mintx quant` on the full catalog and 5 million pairs defined unique support as ≥1. Restricting standard-group rescue to these members gave 17,765 matches (`require_uniq`). Adding all uniquely supported nonrepresentatives gave 18,742 (`add_uniq`).

One warm assembly replay per species and mode in alternating order totaled 83.48 s (standard) and 83.15 s (distinct), insufficient for speed ranking. Selection with ranking and uncompressed FASTA added 0.673 s and 0.670 s, summing medians of five warm runs after one warmup per species and mode. Combined wall time exceeded standard assembly by 0.81% and 0.41% respectively. The group table reports peak RSS in bytes.

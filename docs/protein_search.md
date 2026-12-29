# Swiss-Prot protein search

[MinTx annotation](guide.md#optional-swiss-prot-annotation) searches the final representatives if requested, otherwise the full assembly. It leaves the sequences and selection unchanged.

- **DIAMOND** [blastx](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options) is the default and reuses a `.dmnd` index. Select it explicitly with `assemble --annotation-mode diamond` or `swissprot annotate --mode annotate`.
- **Native search** (`--annotation-mode native` or standalone `--mode native`) needs no external program. It builds a protein index in memory on each invocation. It took longer in the [paired timing](#paired-timing) and missed the [agreement target](#agreement-on-assembled-transcripts) when the query species was absent from Swiss-Prot.
- **Sketch** (standalone `--mode sketch`) is a legacy approximation based on shared peptide 5-mers. Its synthetic fields are unsuitable for alignment statistics.

In `mintx swissprot annotate`, `--query` must point to a regular file because MinTx reopens it to validate the evidence. Empty files and symlinks to regular files are accepted. MinTx rejects directories and named pipes (FIFOs) before accessing the cache, downloading data, staging output or running DIAMOND. `--mode off` skips the check and does no work.

## Shared cache locks

Leave `locks/*.flock` files in place. The operating system releases the lock when the owner exits. On Unix, MinTx stops before writing if the lock file disappears, is replaced or becomes a symbolic or hard link while a job waits. Let all jobs using the cache finish before repairing it, or select a fresh directory with `--db-dir`.

## Swiss-Prot cache manifests

MinTx uses the full `--swissprot-url` for transfers. In newly written `manifest.tsv` files, the `url` field keeps the HTTPS scheme, host, port and path. It omits the username and password, query and fragment. Local paths and `file://` names keep literal `?` and `#` characters. MinTx replaces tabs and line breaks in manifest values with spaces.

Secrets in paths remain visible. Reusing a cache leaves its existing manifest unchanged, so check older manifests before sharing them.

For installation or repair, MinTx records the presence, size and modification time of `uniprot_sprot.fasta.gz`, `manifest.tsv` and `gzip-verified-v1` before downloading or copying the FASTA. On Unix it also checks device, inode, change time and hard links. After staging, MinTx rechecks the held lock, the DIAMOND index and all three destinations before the first rename. If a destination appears, disappears or changes, MinTx stops and leaves all three as found.

When refreshing `gzip-verified-v1` for an existing FASTA, MinTx uses metadata from the file it opened for validation. It rechecks the held lock, FASTA and stamp destination before writing the stamp and ignores the manifest.

Metadata checks cannot detect edits that preserve all checked fields or prevent changes between the final checks and renames.

## DIAMOND indexes

MinTx downloads a missing or corrupt cached gzip FASTA only if `uniprot_sprot.dmnd` is absent or a plain empty file. This check runs even without `--diamond-db` because a later search could reuse an index built from a different FASTA. Any other entry, including a dangling or looping symlink or a link to an empty file, stops the download and leaves the cache files unchanged. Use `--db-dir` to select a fresh directory.

`mintx db ensure swissprot --diamond-db` and DIAMOND annotation reuse `uniprot_sprot.dmnd` beside the FASTA if it is a non-empty regular file or a symbolic link to one. MinTx builds a missing index and rebuilds a plain empty file. It leaves directories, special files and links to missing, empty or non-regular targets in place and reports an error. MinTx publishes the staged `diamond makedb` output only if the file itself is regular and non-empty. Staged symbolic links are rejected.

If a valid index appears during `diamond makedb`, MinTx reuses it. On Unix, MinTx rechecks the DIAMOND lock just before publishing a new index. If the lock file disappears, is replaced by another file or a symlink, or gains a hard link, MinTx reports an error and leaves the index absent or empty.

## Evidence fields

MinTx checks that each staged DIAMOND output, including intermediate `blastp` hits, is a regular file before opening it. Empty files are valid for searches with no hits. MinTx rejects staged symlinks and named pipes. After DIAMOND finishes, MinTx rechecks all evidence and summary destinations before publishing any of them.

Both alignment methods report up to five subjects per transcript at E ≤ `1e-5`. The [MinTx wrapper](../src/swissprot.rs) requests `--max-target-seqs 5` from DIAMOND. Native search keeps the best alignment per subject ID and ranks subjects by decreasing bit score, breaking ties by ID.

`assemble --annotation-out` and `swissprot annotate --evidence-out` write the same headerless TSV. A `.gz` suffix (case-insensitive) enables gzip compression for either output and for `swissprot annotate --candidate-summary`. Other paths produce plain TSV.

Queries without hits have no evidence rows. Each evidence row has 14 fields in this order.

```text
qseqid  sseqid  pident  length  mismatch  gapopen  qstart  qend  sstart  send  evalue  bitscore  qframe  stitle
```

The two IDs precede percentage identity, alignment length in columns, mismatches and gap openings. Coordinates are one-based and inclusive, in nucleotides for the query and amino acids for the subject. Query coordinates decrease on the reverse strand. The last four fields give the E-value, bit score, signed query frame (±1, ±2 or ±3) and subject title.

Both `bitscore` and `pident` must be finite. Percentage identity must be between 0 and 100 inclusive. If a row violates these limits, MinTx reports the column and line number and leaves existing evidence and candidate summaries unchanged.

In candidate summaries, `evidence_path` displays each tab, carriage return and line feed as a space so the path stays in one TSV field. The evidence file keeps its original path on disk.

`swissprot annotate` requires a finite, non-negative `--top-hit-min-bitscore-margin` (default 5). A candidate with two or more accessions is ambiguous when the top two bit scores differ by less than this margin. A margin of 0 permits ties.

## Native search method

Native search uses the Robinson & Robinson (1991) background frequencies and BLOSUM62 scores matching the NCBI BLAST matrix (see [third-party notices](../THIRD_PARTY_NOTICES)).

1. **Find seeds.** [MinTx](../src/swissprot/native.rs) translates all six frames with the chosen genetic code. Stops and ambiguous residues break seeds. MinTx masks biased 16-residue windows and recurring 8-mers for seeding but retains the residues for alignment. A spaced seed uses six of nine positions in a 13-letter alphabet. The index keeps the first 1,024 positions per seed. Runs of at least 60 residues can also use five positions if the combined list has at most 1,536 entries.
2. **Align candidates.** MinTx extends seeds without gaps up to 512 residues in either direction, stopping if the score falls 18 points below its best value. At most 32 combinations of subject and frame per query reach Smith–Waterman alignment with BLOSUM62 and a gap cost of 11 plus gap length. The band extends 48 residues either side of the seed diagonal and at most 4,096 query residues either side of the anchor. A hit needs support outside masked regions. These limits can miss divergent, repetitive or long gapped matches.
3. **Adjust for composition.** MinTx compares smoothed residue frequencies in each aligned span with background frequencies. If either span is biased, it can reduce the substitution score and apply a further penalty per aligned pair for strong bias. It keeps the alignment path and gap costs fixed. This one-pass approximation draws on [Schäffer et al. (2001)](https://doi.org/10.1093/nar/29.14.2994) and [NCBI's composition-based statistics](https://blast.ncbi.nlm.nih.gov/doc/blast-topics/blastsearchparams.html).
4. **Estimate significance.** For adjusted score `S`, MinTx uses [NCBI's gapped BLOSUM62 parameters](https://trace.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__stat_8c_source.html) to estimate bits `B = (0.267 × S − ln(0.041)) / ln(2)` and `E = m × n × 2^(-B)`. Here `m` sums the translated lengths of all six frames and `n` counts database residues. MinTx applies no finite-size correction or refitting after rescoring. Scores, E-values and rankings can differ from DIAMOND's.

The protein sequences, index, current query FASTA, hits and worker buffers must fit in RAM. The index uses 32-bit positions, including one separator per protein. Assembly's `--max-memory` does not limit native search.

## Builds and database

The searches used four threads on an Apple M2 Max running macOS arm64. Native results came from a release build of MinTx `a2cc1e75` (0.5.1 working tree, distinct from the published tag) with search code at `30ba9c1a`. The real-sample DIAMOND results came from earlier MinTx 0.5.0 runs with the same wrapper settings, DIAMOND 2.2.6 blastx (`--mode annotate`) and a prebuilt database.

The full [Swiss-Prot FASTA](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz) contained 576,073 records. The current release can change. The compressed file had SHA-256 `ee99d69f61547d4730fb5e3f71fa574447fbf51f7e841704a3b0f18b98321ac5`.

## Agreement on assembled transcripts

For native search to become the default, the **top accession had to agree for at least 95% of clear DIAMOND hits in each challenge**. A clear hit scored at least 80 bits with E ≤ `1e-10`. The next distinct reported accession had to be absent or at least 10 bits lower. A missing native hit counted as a disagreement.

- **Plant** used 29,644 representatives from all 12,516,488 pairs of *Arabidopsis thaliana* [DRR016127](https://www.ebi.ac.uk/ena/browser/view/DRR016127). The reads came from SRA Lite. A historical run at commit `a2cc1e75` used all pairs from the ENA FASTQ files and produced 29,511 representatives.
- **Fly** used 12,043 representatives from the first 1,000,000 pairs of *Drosophila melanogaster* [SRR27930027](https://www.ebi.ac.uk/ena/browser/view/SRR27930027).
- **Distant** reused the same fly queries, so the two comparisons are dependent. Both searches used the 572,161 Swiss-Prot records left after removing all 3,912 with `OX=7227`.
- **[SRR12141748](https://www.ebi.ac.uk/ena/browser/view/SRR12141748)** was an additional plant check using 951,813 ENA read pairs and 1,685 representatives.

The [comparison script](../bench/compare_protein_search.py) keeps the best bit score per accession, using the lowest E-value at that score. It ranks equal scores alphabetically by accession. Counts refer to queries. Recovery means any native hit among queries with a DIAMOND hit. Top agreement requires the same first accession.

| Measure | Plant | Fly | Distant | SRR12141748 |
|---|---:|---:|---:|---:|
| DIAMOND hit | 22,107/29,644 | 7,483/12,043 | 6,318/12,043 | 902/1,685 |
| Native hit | 22,428/29,644 | 7,871/12,043 | 6,828/12,043 | 890/1,685 |
| Both methods | 21,916/29,644 | 7,395/12,043 | 6,197/12,043 | 848/1,685 |
| DIAMOND only | 191/29,644 | 88/12,043 | 121/12,043 | 54/1,685 |
| Native only | 512/29,644 | 476/12,043 | 631/12,043 | 42/1,685 |
| Hit recovery | 21,916/22,107 (99.14%) | 7,395/7,483 (98.82%) | 6,197/6,318 (98.08%) | 848/902 (94.01%) |
| DIAMOND hit among native hits | 21,916/22,428 | 7,395/7,871 | 6,197/6,828 | 848/890 |
| Top agreement, all DIAMOND hits | 21,033/22,107 (95.14%) | 6,206/7,483 (82.93%) | 4,169/6,318 (65.99%) | 825/902 (91.46%) |
| Shared top accession allowing ties | 21,136/22,107 | 6,450/7,483 | 4,576/6,318 | 834/902 |
| DIAMOND top in native top five | 21,612/22,107 | 7,111/7,483 | 5,709/6,318 | 841/902 |
| Hit recovery, clear hits | 18,133/18,141 | 4,335/4,340 | 1,166/1,171 | 522/525 |
| **Top agreement, clear hits** | **17,975/18,141 (99.08%)** | **4,201/4,340 (96.80%)** | **961/1,171 (82.07%)** | **519/525 (98.86%)** |

**DIAMOND remains the default.** Distant fell below 95%. Of its 1,171 clear hits, native search ranked a different accession first for 205 and found no hit for five. DIAMOND is the comparator. Without independent labels, agreement cannot establish biological accuracy or tell us whether extra hits from either method are correct.

## Synthetic controls

The [control generator](../bench/compare_protein_search.py) samples *A. thaliana* proteins of 100–400 residues with unique sequences in the full Swiss-Prot FASTA. It excludes annotated fragments, synthetic and artificial proteins and favours less repetitive sequences. For each protein it generates four nucleotide queries, cycling through the six reading frames under code 1. The positives encode the original protein or one with 15% of residues substituted. The negatives shuffle whole codons or repeat a single codon.

The first 150 proteins (seed `42`) informed development. Before composition correction, native search reported hits for 2/150 shuffled queries. For a separate held-out check we generated 500 quartets with seed `20261226`, discarded each quartet whose source accession occurred in the first set and retained the first 400 remaining quartets in order.

The table compares DIAMOND with the corrected native search. For exact and diverged queries it counts the source accession at rank one. For each negative control it counts **any** hit.

| Sample | Search | Exact | Diverged | Shuffled | Low complexity |
|---|---|---:|---:|---:|---:|
| Initial | DIAMOND | 150/150 | 149/150 | 0/150 | 0/150 |
| Initial | Native | 149/150 | 149/150 | 0/150 | 0/150 |
| Held out | DIAMOND | 399/400 | 399/400 | 0/400 | 0/400 |
| Held out | Native | 399/400 | 399/400 | 0/400 | 0/400 |

Both searches found hits for all 300 initial and 800 held-out positives. They agreed on the top accession for 297/300 and 796/800 respectively. A related sequence can outrank the source even for an exact query. The held-out accessions are distinct from the initial ones, but related proteins can occur in both sets. All sources are present in the search database. These controls cannot establish accuracy for distant homologues or real transcript errors.

## Paired timing

A separate comparison used only the 12,043 fly queries and the full Swiss-Prot database. Both searches used the same MinTx `a2cc1e75` release binary and four threads. The FASTA was on disk and DIAMOND's `.dmnd` was prebuilt. Each native timing included rebuilding the in-memory index.

Each method ran once to warm up, then three times in timed pairs. The order reversed between pairs. All six timed outputs matched their respective reference TSVs byte for byte.

| Search | Median wall time (s) | Range (s) | Median peak RSS (MiB) |
|---|---:|---:|---:|
| DIAMOND | 25.95 | 15.35–26.67 | 1,150.9 |
| Native | 152.23 | 66.44–154.76 | 1,203.7 |

Native search had 5.87 times the median wall time and 4.6% higher median peak RSS. The wide timing ranges and single query set limit the comparison to this workload and index setup.

## Reproducing the comparison

Run the blocks in one Bash session from the project root with MinTx, DIAMOND 2.2.6 and Python 3.10 or newer. Use the representative FASTAs described above as `plant.fa`, `fly.fa` and `SRR12141748.fa`. Put the matching compressed Swiss-Prot file in a fresh `full` directory. MinTx reuses `uniprot_sprot.dmnd` next to the FASTA, so keep the filtered database in a separate directory.

### Search the same queries and database

```bash
set -e -o pipefail
full=full/uniprot_sprot.fasta.gz
diamond makedb --in "$full" --db full/uniprot_sprot --threads 4

compare_searches() {
  local name=$1 query=$2 db=$3
  shift 3
  mintx swissprot annotate --mode annotate --query "$query" \
    --swissprot-fasta "$db" --no-auto-download-db --threads 4 \
    --genetic-code 1 --evidence-out "$name.diamond.tsv"
  mintx swissprot annotate --mode native --query "$query" \
    --swissprot-fasta "$db" --no-auto-download-db --threads 4 \
    --genetic-code 1 --evidence-out "$name.native.tsv"
  python3 bench/compare_protein_search.py compare --query "$query" \
    --diamond "$name.diamond.tsv" --native "$name.native.tsv" \
    --output "$name.json" "$@"
}

compare_searches plant plant.fa "$full"
compare_searches fly fly.fa "$full"
compare_searches SRR12141748 SRR12141748.fa "$full"
```

### Remove the fly species for the stress test

```bash
mkdir distant
filtered=distant/uniprot_sprot.fasta
gzip -dc "$full" | awk '/^>/ {keep = $0 !~ /[[:space:]]OX=7227([[:space:]]|$)/} keep' > "$filtered"
diamond makedb --in "$filtered" --db distant/uniprot_sprot --threads 4
compare_searches distant fly.fa "$filtered"
```

### Generate and score the controls

The generator writes two FASTA lines per query and four queries per protein. Keep the original IDs and matching truth rows when selecting held-out quartets.

```bash
python3 bench/compare_protein_search.py controls --swissprot "$full" \
  --seed 42 --count 150 --query controls.fa --truth controls.truth.tsv
python3 bench/compare_protein_search.py controls --swissprot "$full" \
  --seed 20261226 --count 500 --query pool.fa --truth pool.truth.tsv

python3 - <<'PY'
from pathlib import Path

def lines(path):
    return Path(path).read_text().splitlines(keepends=True)

used = {row.split()[2] for row in lines("controls.truth.tsv")[1::4]}
header, *rows = lines("pool.truth.tsv")
seqs = lines("pool.fa")
keep = [i for i in range(0, len(rows), 4) if rows[i].split()[2] not in used][:400]
assert len(keep) == 400
with open("holdout.fa", "w") as fasta, open("holdout.truth.tsv", "w") as truth:
    truth.write(header)
    for i in keep:
        fasta.writelines(seqs[2*i:2*i+8])
        truth.writelines(rows[i:i+4])
PY

compare_searches controls controls.fa "$full" --truth controls.truth.tsv
compare_searches holdout holdout.fa "$full" --truth holdout.truth.tsv
```

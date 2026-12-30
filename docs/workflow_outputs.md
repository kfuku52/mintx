# Workflow outputs and analysis

These examples use the manifests and batch directories from
[Bulk RNA workflows](workflow.md). Each command writes to a new directory.
Use local files and the same species and translation settings as in the
original run. For all options, run `mintx workflow COMMAND --help`.

## Compare short-read libraries against one catalog

Choose one nucleotide FASTA with unique IDs from the same species, for
example a reviewed reference or a jointly assembled catalog. The explicit
`--taxid` declares its origin. Filenames and sequence IDs cannot prove it.
Never concatenate per-sample abundance tables by local names such as `tx1`.

```bash
mintx workflow quant --transcripts common.fa.gz --taxid 3702 \
  --manifest leaf1.json --manifest leaf2.json \
  --manifest root1.json --manifest root2.json \
  --condition leaf --condition leaf --condition root --condition root \
  --organism eukaryote -t 4 -o comparison
```

Supply at least two local manifests in column order. For resolved runs use
the corresponding `downloaded/0001.input.json` etc. Each sample needs a
unique ID, distinct read files and a matching TaxID. Only the short component
of a hybrid library is fitted. The command uses the sample reader with auto
trimming and the native bias-aware fit. All runs within a library contribute
to one fit. Missing data, duplicate identifiers, order or length mismatches,
invalid totals and entirely unassigned libraries fail the comparison.

* `samples.tsv` has `sample taxid condition manifest catalog_sha256 library
  layout`. Omitted conditions are `.`. Each numbered TSV is the original
  [transcript fit](quantification.md), with Name, Length, EffectiveLength,
  TPM, NumReads, UniqueFragments and AmbiguousFragments.
* `quant.json` records the MinTx version and executable digest, catalog and
  its SHA-256, TaxID, settings, and ordered samples with condition, manifest
  path and digest, numbered result file and run reports including post-trim
  read digests. Use `samples.tsv` as the design table in R.
* Matrix TSVs have `transcript` then sample IDs as the header. Rows follow
  catalog order. `counts.tsv` contains fractional estimated fragment counts,
  `integer_counts.tsv` their nearest integers, `tpm.tsv` TPM, and
  `effective_length.tsv` sample-specific effective lengths.
* `length_scaled.tsv` uses the lengthScaledTPM approach. Multiply TPM by
  each transcript's **mean effective length across samples**, then rescale
  each column to its original sum of fractional fragment counts.
  `length_scaled_integer.tsv` rounds those adjusted estimates to the nearest
  integer, halves up. Rounding can change totals or eliminate tiny counts.
  Keep raw estimates for auditing. **Never use TPM as counts.** Do not
  apply another length offset to the adjusted matrices.

### R import for DESeq2 and edgeR

Use biological replicates with an appropriate design. Here both analyses
compare root with leaf at transcript level. Preserve the literal sample IDs,
including those that R would otherwise rename.

```r
read_matrix <- function(file) {
  x <- read.delim(file.path("comparison", file), row.names=1,
                  colClasses=c("character", rep("numeric", nrow(meta))),
                  check.names=FALSE, quote="", comment.char="", na.strings=NULL)
  as.matrix(x)
}
meta <- read.delim("comparison/samples.tsv", row.names=1, check.names=FALSE,
                   colClasses="character", quote="", comment.char="", na.strings=NULL)
meta$condition <- relevel(factor(meta$condition), ref="leaf")
k <- read_matrix("length_scaled_integer.tsv")
y <- read_matrix("length_scaled.tsv")
stopifnot(identical(colnames(k), rownames(meta)), identical(dimnames(k), dimnames(y)),
          all(is.finite(k)), all(k >= 0), all(k == round(k)), all(is.finite(y)),
          all(y >= 0), all(colSums(k) > 0), all(colSums(y) > 0))

library(DESeq2)
dds <- DESeqDataSetFromMatrix(k, meta, design=~condition)
dds <- DESeq(dds)
res <- results(dds, contrast=c("condition", "root", "leaf"))

library(edgeR)
design <- model.matrix(~condition, data=meta)
d <- DGEList(counts=y, samples=meta)
d <- d[filterByExpr(d, design=design), , keep.lib.sizes=FALSE]
d <- calcNormFactors(d)
d <- estimateDisp(d, design)
fit <- glmQLFit(d, design)
test <- glmQLFTest(fit, coef="conditionroot")
```

The engine estimates fragment allocations among competing transcripts.
Neither import propagates allocation uncertainty or recovers absent
isoforms. Inspect mapping rates and replicate structure. These are
transcript-level results. Gene-level analysis needs a validated transcript
to gene mapping.

## Representative CDS, proteins and incomplete predictions

The following describes the default export. For within-group rescue and
matched cDNA, CDS and proteins for all complete isoforms, see
[products --complete-fallback](coassemble.md#choose-complete-products).

```bash
mintx workflow products --sample batch/0001 --prefix Ath --min-aa 50 -o coding
mintx workflow products --sample batch/0001 --prefix Ath --cds-only -o cds
```

Use `--cds-only` for a directory containing just `representatives.cds.fa`.
This skips partial prediction and reports the number of missing calls on stderr.
For orthogroup inference, use the default export. Copy each species’ matched
`representatives.proteins.fa` into one input directory with a distinct filename
such as `Arabidopsis_thaliana.fa`. Keep the paired CDS file and mapping outside
that directory for later codon analyses. A representative is a selection from
a transcript group. It does not establish a gene boundary or orthology.

The input can be an earlier finished `mintx sample`. The reader checks
`run.json`, `summary.json` and recorded SHA-256 values for consumed files,
including gzip files. Short and hybrid samples use `assembly/map.tsv`.
Long-only samples use `long-quant/map.tsv`. A selected transcript maps to
itself. Map and ORF rows must match the full catalog in order, including
transcript IDs and lengths. CDS and protein FASTAs may be in different
orders. The exporter matches each complete call by ID and checks both
lengths, even with `--cds-only`. Missing, duplicate or extra records fail.

* `representatives.cds.fa` and `representatives.proteins.fa` have identical
  ordered IDs. Only selected representatives with existing complete CDS
  **and** matching protein are exported. CDS includes the stop and protein
  omits it. IDs are the original transcript token with optional `PREFIX_`.
  Use unique prefixes across orthogroup inputs.
* `mapping.tsv` lists `transcript representative complete_id status partial_id`
  for every transcript. `.` marks absence. Status is `exported`,
  `non_representative` or `representative_uncalled`. No other member replaces
  an uncalled choice. `counts.json` gives representative, exported, skipped
  and partial totals.
* For every uncalled transcript, including non-representatives, the command
  scans three frames on both strands with the recorded nuclear code and
  ATG or table initiation policy. A prediction must reach a physical end
  within the last incomplete codon. Ambiguity breaks the segment. An open
  left end ending in a definite stop without an initiation site lacks the
  5′ end. A start continuing to the right edge lacks the 3′ end. A frame
  spanning both edges with no start or stop lacks both ends. The minimum is
  50 amino acids by default. Prefer a one-ended call, then longer peptide,
  then forward strand and earlier frame. Dual-use stops translate internally.
* `partial.cds.fa` and `partial.proteins.fa` pair by ID. `partial.tsv` gives
  `id transcript strand start end missing aa genetic_code orf_starts`.
  Coordinates are one-based, inclusive, on the input transcript, including
  a present stop. Sequences are in coding orientation. `5prime`, `3prime`
  and `both` describe missing ends in that orientation. These are hypotheses.
  Long open frames occur by chance and an internal start can be misleading.
  The existing complete calls and map are never changed.

## Confidence, taxonomic flags and saturation

```bash
mintx workflow qc --sample batch/0001 -o confidence
mintx workflow qc --sample batch/0001 --references controls.fa \
  --labels labels.tsv --expected 3702 -o screened
mintx workflow saturation --manifest leaf1.json --depths 100000,500000,1000000 \
  --organism eukaryote --genetic-code 1 --lineage db/eukaryota_odb12 \
  -t 4 -o curve
```

QC reads the catalog, support, abundance and ORF records together. Each
table must contain exactly one row per transcript in catalog order.

`confidence.tsv` gives `transcript score support_metric support support_points
units expression expression_points orf uncertainty orf_points`. The score
sums three components, each worth 0–2 points.

| Evidence | One point | Two points |
| --- | --- | --- |
| Mean graph depth or long-only consensus reads | ≥2 | ≥5 |
| Short TPM or long-only CPM | >0 | ≥1 |
| Complete ORF | Strand tie or dual-use uncertainty | Predicted without these flags |

Below threshold or uncalled contributes zero. The original ORF uncertainty
column explains missing coding evidence. This is a transparent priority
score. High expression and depth are correlated. A low score is compatible
with real rare or noncoding RNA.

Provide nucleotide FASTA and matching `labels.tsv` together. Use exactly
one row per unique FASTA token and use a common taxonomic level for controls
and expected IDs. For example,

```tsv
reference	taxid	class
host	3702	nuclear
ribosome	3702	rRNA
mito	3702	mitochondrial
chloroplast	3702	plastid
bacterial	562	nuclear
```

`screen.tsv` has `transcript taxid class matched_21mers distinct_21mers
fraction strength flag`. Each row describes one matched taxon/class group.
The fraction uses all distinct canonical ACGT 21-mers in the transcript.
Three matches support a group. Fewer are weak. Multiple supported groups
are ambiguous. Supported groups outside the expected set are flagged as
`possible_contaminant`. By default the set contains available input,
resolved and species TaxIDs. `--expected 3702,3711` instead accepts those
exact IDs. There is no automatic ancestor expansion. A missing control panel
yields `not_screened` and no hits yield `no_match`. Shared or repetitive
sequence, incomplete controls, conserved genes and organelle transfers can
mislead. Every transcript is retained.

Saturation runs a fresh short-read assembly at each strictly increasing
read limit. It uses the same ordered sample stream after auto trimming,
counting mates individually without splitting pairs. Each deeper pass
must reproduce the SHA-256 of the previous retained prefix at its actual
read count, including mate boundaries, bases and available qualities.
A changed prefix invalidates the series. Only short reads
contribute. `curve.tsv` columns are `read_limit actual_reads bases transcripts
transcript_bases C_pct`. Each depth retains its FASTA and assembly report.
The optional `--lineage` must point to a local marker directory or archive.
The lineage must stay unchanged throughout the series. Native marker
tables are retained for nonempty assemblies. Missing
completeness is `.`. Repeated effective depths fail. Prefixes may reflect
lane order, and graph choices can change with depth. Transcript yield may
decrease. Neither a plateau nor a native marker estimate proves saturation.

## Re-annotate a finished catalog

Use existing native or DIAMOND Swiss-Prot hits against the exact full
catalog, or first run the offline native search shown here. Match the
catalog compression and translation code. Sketch output is unsuitable.

```bash
mintx swissprot annotate --mode native --query batch/0001/assembly/full.fa.gz \
  --genetic-code 1 --swissprot-fasta uniprot_sprot.fasta.gz \
  --no-auto-download-db --evidence-out hits.tsv.gz --bind-query
mintx workflow annotate --sample batch/0001 --hits hits.tsv.gz \
  --mapping terms.tsv --source native-sprot-2026_01 -o functions
mintx workflow report --batch batch --annotation functions -o updated-report
```

With `--bind-query`, use `hits.tsv.gz` for compressed evidence or
`hits.tsv` for plain text. The importer requires the adjacent sidecar
`hits.tsv.gz.json` or `hits.tsv.json`, respectively. All output names
must be free, including any candidate evidence and summary files. Keep the
hits file unchanged. Recompressing the same rows can change the checksum.

| Field | Value |
| --- | --- |
| `schema` | Integer 1 |
| `catalog_sha256` | Lowercase SHA-256 of the exact full FASTA file used for the search |
| `hits_sha256` | Lowercase SHA-256 of the exact alignment file |
| `genetic_code` | Numeric NCBI translation table used for the search |
| `top_hit_min_bitscore_margin` | Nonnegative ambiguity threshold from the search. Earlier records without this field use five bits |
| `engine` | Search engine recorded by MinTx, either `native` or `diamond` |
| `mintx_version` | MinTx version used for the search |
| `database_sha256` | SHA-256 of the reference FASTA for native search or the DIAMOND index |

Hashes cover stored bytes, including gzip compression where present.
For earlier or external alignments, supply the first four fields from the
original search records and any available search metadata. If the original query or translation table is
uncertain, repeat the search on the saved catalog. Local transcript IDs
can recur in different assemblies. Rewriting a checksum using a different
catalog would invalidate the evidence. The importer checks the binding
and tracks the catalog, alignments, mapping and sidecar through publication.
Checksums detect mismatches and do not authenticate a claimed source.

The headerless [alignment format](protein_search.md#evidence-fields) has
`qseqid sseqid pident length mismatch gapopen qstart qend sstart send
evalue bitscore qframe stitle`. Use genuine translated alignments with
E ≤ 10^-5. Query coordinates are one-based inclusive nucleotides and subject
coordinates are one-based inclusive amino acids. The importer checks query
IDs, bounds, strand, frame offset, whole-codon spans and consistency with
alignment columns, gap openings, mismatches and percent identity (allowing
rounding to one decimal place). Frameshift alignments are unsupported.
Keep the search version and database release in `--source`. An alignment
table alone cannot establish the identity of an assembly that reused the
same IDs or verify the subject sequence.

`terms.tsv` contains one curated row per accession. Use semicolon-separated
GO IDs, four-part EC numbers or Pfam family IDs. Use `.` for absent fields
and identify the mapping release in `source`. For example, the following
row illustrates the syntax with a synthetic accession.

```tsv
accession	go	ec	pfam	source
TEST01	GO:0000123;GO:0000456	1.1.1.1	PF00001	demo-v1
```

* `alignments.tsv` retains every imported alignment. `annotations.tsv` gives
  `transcript alignment_source hits accession bitscore margin query_coverage
  guidance status go ec pfam mapping_source`. The existing Swiss-Prot summary
  ranks by best bit score per accession, breaks ties by ID and computes
  union coverage of the top accession's query spans. A margin below the
  recorded threshold with competing accessions is ambiguous. With one
  accession the reported margin is the top score. Segments on a common
  subject must advance in protein order along the translated query.
  Negative frames traverse the query from high coordinates to low.
  Conflicting order, subjects or frames weaken guidance.
* Terms are **inferred** from the top accession alone. Ambiguity,
  discordant alignments or less than half-query coverage yield
  `inferred_uncertain`. `no_hit` and `unmapped` distinguish missing alignment
  from missing curated evidence. Pfam transfer is homology inference,
  separate from an observed domain search. Neither GO nor EC transfer
  establishes biological activity.
* `annotation.json` embeds the search receipt including the engine, MinTx
  version and SHA-256 of the native reference FASTA or DIAMOND index.
  The report verifies digests for both alignments and annotations.
  The file also records sample path, genetic code, ambiguity threshold,
  catalog, hit, mapping and annotation table digests, source, transcript
  total and aligned and mapped counts. Repeat `--annotation DIR` for
  additional jobs. Keep `annotations.tsv` and `alignments.tsv` with each record. Report generation
  validates the batch status against its plan and checksum, checks the
  catalog and translation code, and recounts the ordered annotation rows.
  The standalone HTML gives the mapped fraction, including
  uncertain transfers. Jobs without supplied annotation remain unavailable.
  No assembly or original sample files are rewritten.

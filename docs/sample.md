# Offline bulk RNA samples

`mintx sample` (0.9.1) accepts one short library, one long library or a
matched short and long pair from local files. Long and hybrid support
is experimental. The workflow never resolves accessions, downloads
databases, calls an external read converter or performs functional
annotation. It preserves the original short-only manifest and outputs.

## Run a sample

Put a JSON manifest next to the reads. For example, save this as `leaf.json`.

```json
{
  "sample": "leaf_01",
  "library": "leaf_01_polyA",
  "library_type": "bulk-rna",
  "layout": "PE",
  "taxid": 3702,
  "runs": [
    {"id": "lane_02", "left": "lane2_R1.fq.gz", "right": "lane2_R2.fq.gz"},
    {"id": "lane_01", "left": "lane1.sra"}
  ]
}
```

```bash
mintx sample --manifest leaf.json --taxdump taxdump-2026-12 \
  --db-dir db --contaminants controls.fa -t 4 -o leaf
mintx sample --manifest leaf.json --taxdump taxdump-2026-12 \
  --db-dir db --contaminants controls.fa -t 4 -o leaf --resume
```

For a single-end library use `"layout": "SE"` and, for example,
`"runs": [{"id": "r1", "left": "r1.fq.bz2"}]`. Each path in the manifest
is relative to that file unless absolute. Other command paths are relative
to the working directory. Use UTF-8 input paths, including the resolved
targets of symlinks. Choose a fresh output directory under an existing
parent. Keep it separate from all three taxdump filenames, even when
`merged.dmp` is absent. Use `--help` for graph k, length and thread options.

### Optional short-read profile and phased FASTA

In MinTx 0.11.0, add [`--profile-out leaf.raw.json`](profile.md) to profile
raw short reads, including those in a hybrid sample. With a profile you may
supply `--profile-individuals`, `--profile-ploidy` or `--profile-strand`.
Omit unknown metadata. The heterozygosity (H) proxy requires
`--profile-individuals 1` without declared haploidy. It describes expressed
RNA and cannot establish genomic H.

For short-only samples, [`--phased-out leaf.alt.fa`](phasing.md) independently
writes an alternative FASTA. Both options leave the primary assembly,
quantification, GFA and other sample products unchanged. See the
[validation results and costs](diversity_validation.md).

Choose separate new files under existing parents **outside** the sample
directory. Each file's own `.gz` suffix selects compression. On `--resume`
you can add or omit either request or change profile options without
changing the sealed plan. MinTx validates the sample and recomputes requested
sidecars. All existing requested files must match byte for byte after
decompression before it creates missing ones. A mismatch preserves the file
and fails the run. Use a [fresh profile path](profile.md#inputs-outputs-and-resume)
when the JSON changes.

### Long inserts and matched hybrid libraries

For long reads alone save this as `leaf-long.json`. All runs use the same
chemistry. Choose `pacbio`, `ont-cdna`, `ont-drna` or `auto` explicitly.
Use `auto` for unknown chemistry. It uses a fixed preset without detection.

```json
{
  "sample": "leaf_01",
  "taxid": 3702,
  "library_type": "bulk-rna",
  "long": {
    "library": "leaf_ccs",
    "platform": "pacbio",
    "runs": [
      {"id": "cell_01", "path": "inserts.fq.gz"},
      {"id": "cell_02", "path": "inserts.bam"}
    ]
  }
}
```

For a matched hybrid sample use both objects, as in `leaf-hybrid.json`.
The short library uses the same fields as the original flat format.
Both libraries declare the same sample and taxid by sharing the top-level
fields. Use distinct library names. The flat short fields cannot accompany
a `long` object.

```json
{
  "sample": "leaf_01",
  "taxid": 3702,
  "library_type": "bulk-rna",
  "short": {
    "library": "leaf_PE",
    "layout": "PE",
    "runs": [{"id": "lane_01", "left": "R1.fq.gz", "right": "R2.fq.gz"}]
  },
  "long": {
    "library": "leaf_direct",
    "platform": "ont-drna",
    "runs": [{"id": "flowcell_01", "path": "direct.fa.gz"}]
  }
}
```

```bash
mintx sample --manifest leaf-long.json --taxdump taxdump-2026-12 \
  --db-dir db --require-markers --gzip -o leaf-long
mintx sample --manifest leaf-hybrid.json --taxdump taxdump-2026-12 \
  --db-dir db --lineage-mode specific --trim auto -o leaf-hybrid
```

The manifest structure selects the engine. Read lengths and filenames
never select a library type. Supply **basecalled, adapter-trimmed RNA
inserts**, one per record. Remove primers, split concatemers and demultiplex
upstream. Orient direct RNA consistently. Raw signals, unsplit molecules
and barcode processing are outside this workflow. Each long run supplies
only `id` and `path`. Omit mate, interleaving and layout fields.

* Use one format per run. FASTA and Phred+33 FASTQ may be plain, gzip or
  bzip2. Use nonempty IDs and IUPAC nucleotide sequences. U becomes T.
  Do not supply interleaved pairs. Unlabeled pairs cannot be detected.
* [BAM](read_inputs.md#bam) uses unpaired primary records with explicit
  bases, restoring stored reverse complements. A segmented primary record
  fails even if its mate is missing from a name-grouped file. Secondary
  and supplementary alignments are counted separately. Long BAM needs
  neither VDB nor external collation. Short BAM remains unsupported in
  `sample`.
* For local `.sra` and `.sralite`, use one biological insert per retained
  spot. The reader skips technical and empty segments. Paired spots fail.
  The offline VDB requirements below apply even to long-only samples.
* Each library has one or more runs. IDs must be unique across the sample.
  Each library streams in lexicographic ID order, with input order within
  each run. Use zero-padded IDs for numeric ordering. This order matters
  for template choice. Use each read file once. A reference such as
  `--contaminants` must also be distinct from every read file. On Unix
  and Windows these checks cover symlinks and hard links. Use local
  regular files throughout. Standard input, URLs and bare run accessions
  are unsupported. MinTx rejects UNC paths such as `//server/share/reads.fa`
  and `\\?\UNC\server\share\reads.fa` before looking them up. Use local
  drives and keep symlink targets and mounted directories local too.

### Larger offline runs

For a production run with automatic broad marker selection, a local scratch
directory and compressed biological files, use the following command.

```bash
mintx sample --manifest leaf.json --taxdump taxdump-2026-12 \
  --db-dir db --require-markers --gzip --max-memory 8G \
  --scratch-dir /local/scratch -t 4 -o leaf-production
```

* `--require-markers` fails before assembly when the selection policy finds
  no offline match, including if `--db-dir` is omitted. It works with broad,
  specific, mapped and explicit selection. An invalid index or a failed
  assessment stops the run without publishing a summary. A successful
  assessment can still find zero complete markers.
* `--max-memory` accepts positive bytes or binary K, M, G and T units
  (e.g. `512MiB`). Linux and macOS support this cooperative process RSS
  budget. The default is unlimited. The [short assembly and quantification
  engines](v3.md#run) can adjust workers and batch sizes and spill to
  disk. Supply an existing writable directory with `--scratch-dir` to
  place their temporary files there. Both stages use the canonical path
  resolved at startup. MinTx checks the requested path and directory
  identity at stage boundaries and before publication. Retargeting a
  scratch symlink or replacing the directory during a run stops the run.
  Without this option the system temporary directory is used. Scratch
  location alone does not force a spill.
* The same budget applies to [native marker assessment](completeness.md),
  including cache size checks, lineage indexing and marker searches.
  Markers have no disk spill mode. Taxonomy and product export also check
  RSS periodically. Allow space in RAM for the taxdump lookup, read
  sample, control 21-mers, transcript catalog, fitting model and decoded
  marker index at the respective stages. RSS can overshoot between checks.
  A small run may fill only the in-memory tail of a scratch buffer and
  report zero scratch bytes.
* `--gzip` trades CPU time for disk space. MinTx writes and reopens the
  compressed files directly. It keeps JSON plain. The default writes
  plain biological files.

### Input requirements

* Use one biological sample throughout. Keep preparation, orientation and
  layout consistent within each library. Files cannot establish common
  origin. Only `bulk-rna` is accepted. Single-cell, UMI, barcode-dependent,
  small-RNA and mixed protocols within a library are unsupported.
* Short PE means inward-facing mates. Run IDs are case sensitive and
  sorted lexicographically. Records
  within a run stay in input order. Use distinct regular files. Empty runs,
  duplicate inputs, unknown manifest fields, incompatible layouts, missing
  mates and mismatched mate IDs fail. FASTQ may be plain, gzip or bzip2.
  Specify `right` for separate mates or `"interleaved": true` for alternating
  R1/R2 records. Where present, `/1` and `/2` suffixes and Illumina fields
  such as `1:N:0:ACGT` must agree with mate order. An SE run may contain
  labeled reads. Adjacent R1 and R2 labels in either order with the same
  normalized ID indicate interleaved input and fail the SE check. This
  check cannot detect unlabeled or separated pairs. Each run ends
  independently.
* Local `.sra` and `.sralite` require [VDB](read_inputs.md#sra-setup). Omit
  `right` and `interleaved` for archives. VDB spot boundaries define pairs.
  Empty and technical segments are ignored. SE rejects pairs. Each PE archive
  must contain pairs and may also contain singletons. Over two biological
  reads in a spot fails. On Linux and macOS, automatic discovery tries
  libraries under `$CONDA_PREFIX/lib` and then the system loader. For an
  explicit choice set `MINTX_VDB_LIBRARY` to an absolute path to a regular
  file. Bare names and relative overrides fail. MinTx checks which shared
  library supplies the loaded VDB manager even on a completed resume.
  It rejects a loader redirect to a different file for an explicit override.
  The plan records `vdb.library_override`, the canonical `vdb.library_path`,
  `vdb.schema` (the `VDB_SCHEMA` setting), file identity in `files` and a
  digest in `references_sha256`. The digest key is the explicit override
  when supplied, otherwise the canonical library path. Changing the selected
  library invalidates resume. On non-Unix platforms supply an explicit override.
* For SRA inputs, `sample` disables VDB remote repositories in memory before
  opening a manager and verifies the setting. The plan records
  `vdb.remote_access` as `false`. Earlier SRA plans lacking this setting
  require a new output directory. The setting applies through every pass,
  including lazy reference decoding, without writing user configuration.
  A library lacking the required configuration functions fails preflight.
  Reference-compressed archives need their references available locally.
  A missing required reference stops decoding without publishing a summary.
  Keep local reference caches, VDB settings and indirect dependencies fixed
  separately. MinTx does not inventory them. Standalone commands retain
  their usual VDB settings.
* Short assembly and quantification each stream the runs once, opening only the
  current run. No combined FASTQ, decompressed copy or preliminary whole-read
  scan is required. Quantification checks the per-run QC and SHA-256 of the
  ordered retained fragments, including mate layout, lengths, sequences and
  available qualities. These digests cover the input to the core. Both
  passes then use the same adaptive overlap sample and clipping rules.

For Rust callers, `mintx_v3::assemble_stream` and
`mintx_v3::quant::quantify_stream` (including their memory-limited variants
and `quantify_sample`) require a fresh `mintx_io::reads::Reads::from_fragments`
producer for each pass. Supply the same preprocessed fragments in order,
with synthetic qualities omitted. Use the same `Reads::with_limit` budget
for both passes. It counts both mates before overlap or clipping. A producer
is used as soon as it is called, even if it fails or the first fragment
exceeds the budget. Resetting the budget cannot rewind it. Both APIs reject
used producers and raw file readers.

Apply any quality trimming in the producer. Streamed assembly rejects
`Config.trim_quality = true`. Both passes sample the same adaptive prefix,
even with forced substitution correction. `quantify_stream` uses the default
eukaryotic policy. For prokaryotes, pass the assembly organism to
`quantify_sample`. In a `short-study` build, eukaryotic streamed assembly
requires `keep_short_fragments = false` so both passes detect terminal tags.

## Short-read preprocessing

Use `--trim` and graph `-k` for short and hybrid samples. Long-only runs
reject forced trimming settings and nonzero k.

The default `--trim auto` checks quality scores separately for each run.
FASTQ uses Phred+33. For FASTQ and full SRA, MinTx buffers admitted
fragments until it reaches 1,024 fragments or one million bases, whichever
comes first.
A prefix consisting solely of individually constant Q3 or Q30 reads is
`uncertain_lite_like`. Such reads may be genuine low-diversity qualities.
MinTx conservatively ignores scores for that entire run. Declared Lite
archives skip VDB quality cells altogether. Neither class supplies overlap
quality evidence. Other quality modes are `fastq_phred33` and `sra_full`.
Use the correct file suffix. This diagnostic cannot identify every lossy
quality encoding.

For each mate or singleton, remove sequence from the first exact overlap
with the 13-base Illumina or Nextera prefix (`AGATCGGAAGAGC` or
`CTGTCTCTTATAC`, allowing a 10–12 base match at the end). Then remove a
terminal run of at least ten G bases. Where scores are available, trim
the tail while its four-base mean is below Q20, stopping at 15 bases.
Discard the **whole fragment** if either resulting read is shorter than
15. `--trim on` requires per-base scores in every short run. `--trim off` disables
these sample-level filters, retaining short reads. Exact motifs and polyG
can occur naturally. Inspect their counts.

Core processing still applies with `--trim off`. Both sample passes handle
inline tags, paired read-through and overlap consensus before placement or
graph construction. In fragment orientation they clip detected terminal
tags when enabled, then look for a run of 13 A bases within the last 29
bases or 13 T bases within the first 29. Clipping leaves a three-base
anchor at the insert boundary and slices available qualities to match.
Assembly alone may then correct substitutions. [Standalone commands](v3.md#short-read-preprocessing)
share the adapter, polyG, Q20 and short-fragment rules. Their quality
probe covers one budgeted library per pass. Samples probe each run
separately and ignore synthetic scores even with trimming off.
Standalone `quant` also omits the sample-specific terminal clipping in
fragment orientation, so assignments can differ.

## Long-read processing and cost

Long-only assembly uses [standalone consensus](long_reads.md#long-reads-alone).
The engine drops singleton clusters and applies `--min-len` to consensuses.
Low coverage, noise or truncation can split or lose isoforms. Similar
isoforms can collapse. The workflow stops if no transcript survives.
The chemistry defaults apply across the entire ordered library.

| Platform | Consensus and counting seed | Hybrid projection seed | Long-only processing |
|---|---:|---:|---|
| `pacbio` | 21 | 21 | Length sorting, terminal A/T trimming and partial overlaps |
| `ont-cdna` | 13 | 17 | Standard clustering |
| `ont-drna` | 11 | 15 | Oriented inserts and automatic polishing |
| `auto` | 17 | 17 | Standard clustering |

For PacBio, the bounded raw-length sort precedes [poly(A) handling](long_reads.md#standalone-inserts-with-variable-ends).
A window closes at 131,072 records or 512 Mi bases, with a possible
overshoot by one insert. Trimming can remove genuine terminal bases.
`long_trimmed_bases` in the assembly report covers the whole library.

Hybrid assembly uses the short preprocessing above. It projects long
inserts on the compacted graph, allowing [supported paths](long_reads.md#recovering-isoforms)
before standard representative selection. Automatic ORF branching is
off. Only short graph bases can appear in the catalog. There is no
supplemental consensus, resolved subset or long-only end processing.
A lack of spanning votes does not rule out a transcript.

Each long library gets one pass for assembly and one for `long-quant`.
Direct RNA consensus can add [up to two polishing passes](long_reads.md#local-correction-of-standalone-ont-direct-rna).
Each pass opens one run at a time and recomputes per-run QC and SHA-256
over ordered normalized inserts (little-endian 64-bit length then bases).
The comparison covers the input to the engine, before consensus sorting
or trimming. Long qualities and IDs do not enter the fit. The reader
validates FASTQ scores and skips VDB quality cells. Neither graph
projection nor counting applies consensus trimming. Short-library
clipping, quality filtering and polyG removal never apply to long inserts.

No combined read file is needed. On Unix and Windows filesystems with
native [file identity and change times](#resume-and-validation), planning
and completed resume do not scan the raw reads.
Repeated passes repeat decoding and decompression. The RSS budget covers
long processing, but indexes, templates, sorting windows, polishing and
counting data must fit in RAM. Scratch space cannot substitute for this
memory. Hybrid runs also pay for the short graph and short fit. Use
`assembly.long_passes` and the stage resource counters to check the
work performed on your own sample.

## Taxonomy and native marker estimates

Use a frozen NCBI taxdump directory with `nodes.dmp`, `names.dmp` and,
when applicable, `merged.dmp`. MinTx follows merged IDs and parents,
identifies the species ancestor and reads the inherited **nuclear** genetic
code. Snapshot file digests identify the version. It never infers codes from
organelle fields. Unsupported or unavailable codes require `--genetic-code ID`.
An unresolved domain requires `--organism eukaryote` or `--organism prokaryote`.
Both overrides allow a run without `--taxdump`. The manifest still records
the declared taxid, and the summary reports unavailable taxonomy. Supply
`--orf-starts atg` or `--orf-starts table` to override the code-specific
default (ATG for table 1, table starts otherwise).

| Ancestor taxid | Assembly mode | Broad lineage stem |
|---|---|---|
| 2759 | eukaryote | eukaryota |
| 2 | prokaryote | bacteria |
| 2157 | prokaryote | archaea |

By default MinTx tries the broad stem with `_odb12.2`, then `_odb12`.
It checks only the explicit `--db-dir`. For each name it prefers
`completeness/mintx-completeness-v2/NAME.idx` (a named, checksummed
[MinTx cache](completeness.md)), then an unpacked `NAME/` containing the
matching `dataset.cfg`, marker tables and `hmms/`. The database is read-only.
The working directory is never searched for a lineage. Keep sample output
outside candidate index and lineage paths, even for absent candidates.
Invalid resources, including dangling candidate links, fail at lookup.
MinTx verifies the selected index against the plan as it loads the file.
For unpacked lineages it hashes the relative names, lengths and exact bytes
passed to the index builder. The plan also stores `lineage_inventory_sha256`,
a digest of the canonical directory, sorted table and HMM paths and file
identities. MinTx rechecks this inventory through publication and on resume.
By default, missing automatic candidates or an omitted DB yield
`markers.status = unavailable`. Both marker tables must remain absent
in either encoding. Use `--require-markers` to fail on a miss.
Resume rejects unexpected tables and leaves them in place. To require
a particular database use `--lineage eukaryota_odb12.2`. This fails on a miss.

```bash
mintx sample --manifest leaf.json --taxdump taxdump-2026-12 --db-dir db \
  --lineage-mode specific -o leaf-specific
printf '33090\tviridiplantae_odb12.2\n' > lineages.tsv
mintx sample --manifest leaf.json --taxdump taxdump-2026-12 --db-dir db \
  --lineage-map lineages.tsv -o leaf-mapped
```

Specific selection searches from the resolved taxon toward the domain.
At each node a tab-separated mapping (positive taxid and versioned name,
no header, one entry per ID) takes priority over the lowercased scientific
name with spaces replaced by underscores. Supplying a map enables specific
selection. When the input taxid cannot be resolved, an exact mapping for
that ID still works with explicit organism and code. The taxonomy remains
unavailable. Broad candidates come last. An explicit lineage overrides the
automatic policy. The summary records candidates, selected name, fingerprint,
creation date, source checksum and estimator when available. Selection never
uses the marker scores. These native estimates differ from official BUSCO.

### Prepare one taxdump for a cohort

Each start and resume reads and hashes the supplied snapshot. For repeated
runs, you can prepare a smaller snapshot once with Python 3.11 and the
standard library. Start from the frozen local dump. List every manifest's
original taxid, one positive decimal ID per line, without a header. Repeated
IDs are fine. Choose a new directory under an existing local parent.

```bash
printf '3702\n4530\n' > cohort.ids
python3 -B scripts/prepare_sample_taxdump.py --taxdump taxdump-2026-12 \
  --taxids cohort.ids -o cohort-taxdump
mintx sample --manifest leaf.json --taxdump cohort-taxdump --db-dir db \
  --require-markers --gzip -t 4 -o leaf-cohort
mintx sample --manifest leaf.json --taxdump cohort-taxdump --db-dir db \
  --require-markers --gzip -t 4 -o leaf-cohort --resume
```

The utility follows requested merges and retains the resolved nodes, every
parent through root 1, and available scientific names. Original node rows
preserve nuclear-code inheritance. Broad, specific and mapped selection
use the same rules and local marker files. Missing names remain missing.
The utility rejects unresolved IDs, cycles on requested paths, invalid
fields and existing destinations. It keeps parent links in memory and
reads `nodes.dmp` twice, checking both scans against the same SHA-256.
Keep the source files fixed throughout preparation.

Archive `provenance.json` with the subset. It records the requested-to-resolved
mapping and counts, byte lengths and SHA-256 digests for the inputs and
output dump files. MinTx itself still reads the standard dump files and
binds their paths, identities and digests to the run. Switching snapshots
requires a fresh sample output directory. Changes to the original snapshot
do not propagate to a prepared copy. Prepare a new directory when the cohort
or source changes. For unresolved IDs that need the ordinary override
fallbacks, continue using the full snapshot or explicit overrides.

## Output contract

All tables are tab-separated with headers except `assembly/report.tsv`
(key and value). FASTAs, map, confidence and estimates use full-catalog
transcript IDs. Representative IDs are a subset of those IDs. With
`--gzip`, append `.gz` to every `.fa`, `.gfa` and `.tsv` path below,
including the report, filtered candidates and both marker tables.
`stages.STAGE.outputs` uses the actual filenames. Sizes and SHA-256
hashes cover the bytes on disk, including gzip framing.

| Path | Contents |
|---|---|
| `run.json` | Immutable schema 1 plan, ordered manifest, taxonomy, reference hashes, input identities, version and parameters |
| `assembly/full.fa`, `representatives.fa`, `map.tsv` | Full catalog in all modes. Standard representatives and membership here for short and hybrid |
| `assembly/graph.gfa`, `filtered.fa`, `confidence.tsv`, `report.tsv` | Graph, rejected candidates and component support for short and hybrid. Every mode has its own report |
| `assembly/long-evidence.tsv` | Cluster and initial voter counts for long-only, spanning and internal support plus added-path flag for hybrid |
| `long-quant/transcripts.tsv` | Long-only and hybrid insert counts and CPM on the full catalog |
| `long-quant/representatives.fa`, `map.tsv`, `groups.tsv` | Long-only representatives, membership with ORF sizes and grouped insert counts and CPM |
| `products/orfs.tsv`, `cds.fa`, `proteins.fa` | One call or non-call per full transcript and FASTA records for called complete ORFs |
| `products/contamination.tsv` | Adapter match, count of distinct control 21-mers and review flag per transcript |
| `quant/transcripts.tsv`, `groups.tsv` | Short and hybrid only. [Short fit and sums by representative](quantification.md), both bias models tested automatically |
| `markers/completeness.tsv`, `markers.tsv` | Full and representative estimates and individual marker calls when assessed |
| `STAGE/stage.json` | Validated result, predecessor, output sizes and checksums, elapsed microseconds and process peak RSS in bytes |
| `summary.json` | Final schema 1 report with provenance, assembly and per-run QC, products, quantification, markers, resources, stages and validation |

Long-only runs commit `assembly`, `long-quant`, `products` and `markers`
in order. [Long-quant](long_reads.md#long-read-counts-and-partial-transcripts)
chooses representatives and writes the map used to verify ORFs. There
is no graph, short QC, short fit or inferred short strandedness.
Hybrid runs insert `long-quant` after assembly in the original
`assembly`, `products`, `quant`, `markers` sequence. They retain a single
graph-based grouping and report long counts per transcript only.
Marker assessment always uses the full and corresponding representative
FASTA. All products refer to the full catalog.

In the summary, `provenance.mode` is `long` or `hybrid` for these new
manifests. `provenance.long_policy` records the preset and effective
assembly and counting settings. `assembly.long_runs[]` gives each source,
read and base totals, shortest and longest lengths, A/C/G/T/other counts,
reads with ambiguity, excluded alignments and replay digest.
`long_quantification` reports assignments in reads. Ties divide a read
among targets. CPM is per million assigned reads. The workflow checks
counts and CPM totals, including group sums when present. Zero assignments
yield zero CPM. Never add insert counts or cluster support to short
fragment counts, or compare CPM directly with TPM.

For a short library, `assembly.runs[].before` and `after` describe sample preprocessing before core
overlap processing. `acgtn` counts A, C, G, T and all other symbols. Short
means below 25 bases. Low complexity means at least 80% one symbol class.
Quality counters exclude unavailable scores. `quality_trim` means enabled.
The three clipped-base counts exclude any remaining bases in dropped fragments.
The summed post-trim read and base counts must match the assembly input.
`assembly.retained_fragments` counts pairs and singletons after filtering
and must match `quantification.fragments`.

In JSON, assembly flags such as `correction`, `deep_support`,
`keep_short_fragments` and `prune_shallow_fragments` are booleans. Counts,
genetic code IDs and marker percentages are numbers. The five marker
`*_pct` values use a 0–100 scale and the precision of the TSV. Modes,
versions, dates, lineage names and digests such as `source_sha256` are
strings, preserving leading zeros.

CDS coordinates are 1-based inclusive on the original transcript, including
the stop. FASTAs are in coding orientation. The longest complete ORF of at
least 100 residues on either strand follows the representative rule. Ties
prefer forward. Alternative starts encode M, internal dual-use codons retain
their amino acid, and the final stop is absent from the protein. Strand ties
and dual-use tables are flagged. Uncalled records can include partial CDSs.
These are predictions, with no function assigned.

The screen flags either adapter motif on either strand or at least three
distinct canonical 21-mers from `--contaminants` FASTA. Use a compact relevant
panel. Its distinct keys are held in memory. Without controls, screening
covers adapters only. Shared sequence may produce false positives. No
transcripts are removed and the screen cannot establish taxonomic purity.

`quantification` counts fragments once. Ambiguous equals assigned minus
unique, avoiding double counting per-target ambiguity. The 0–1 fields
`assignment_fraction` and `unique_fraction` divide `assigned` and `unique`
respectively by **all retained fragments**, including unassigned ones.
`unique_fraction_of_assigned` divides `unique` by `assigned` and is null
if no fragment was assigned. `zero_tpm` and
`zero_group_tpm` count zeros in the published six-decimal transcript and
group tables. `converged` covers all EM components. `iterations` is the
maximum over components, zero when there is no ambiguity. Under `bias`,
`end1_strength`, `end2_strength` and `gc_strength` are the fitted strengths
(zero means neutral). `neutral_reason` is null when all three are active.
Strand evidence compares uniquely placed SE reads or R1-oriented pairs
(including merged pairs) to predicted complete ORFs excluding strand ties
and dual-use tables. PE archive singletons can be either mate. They remain
in assembly and quantification and contribute no strand votes.
Below 100 observations or three targets the call is insufficient. Sense
fractions ≥0.8, ≤0.2 and 0.4–0.6 indicate forward, reverse and unstranded,
respectively. Other fractions are uncertain. Dominant transcripts and
incorrect ORFs can skew this heuristic. It never changes the fit.

## Resume and validation

Repeat the same command with `--resume`. A process lock protects the run.
The plan includes `gzip`, `require_markers`, `max_memory_bytes`, the supplied
`scratch_dir` and its resolved `scratch_path`. Equivalent binary sizes
such as `96M` and `96MiB` match. For short and hybrid samples, the
`short_study` boolean records the
effective `mintx-v3/short-study` build feature, which enables experimental
terminal tag clipping for eukaryotic pairs. The shared clipping policy is
recorded as `"fragment_clipping": "post_overlap_v1"`. Use the same build
settings for resume. Long and hybrid plans include the ordered runs,
effective long policy and stage order. Version changes, including from 0.8.0,
require a new directory. To change the budget or other settings use a
new output directory. A plain and a compressed copy of the same
stage output cannot coexist. MinTx rejects the conflict and leaves the
files in place.
Stages commit by renaming private work directories without replacing an
existing destination on Linux and macOS. MinTx checks ownership against
open handles before publishing or cleaning up temporary names. Each stage
retains the writers' handles through output hashing. Before sealing, MinTx
compares the SHA-256 of bytes emitted by each writer with the digest read
back from disk. This covers the complete compressed stream for gzip files
and catches same-length edits during writing. MinTx compares temporary
JSON to the serialized bytes after validation and before publication.
If a stage fails before sealing, MinTx leaves any nonempty staging directory intact.
Even an expected filename may belong to another writer. A failed rename
can clean up the sealed files only after their identities are rechecked.
An interrupted stage starts over. Resume ignores leftover
`.in-progress-*` directories. Completed
stages are verified in order, including their output hashes. A completed
summary is checked without rewriting. A gap, damaged output, changed plan
or changed source requires a new directory. MinTx checks input and sealed
output identities at stage boundaries and before publishing the summary.
Keep inputs and completed outputs immutable. Duplicate detection and
provenance use the same input metadata at manifest validation. MinTx checks
it again before creating the output directory. Unix read files use canonical
path, size, mtime, device, inode and ctime to avoid an extra raw data pass.
Windows uses the canonical path, size, mtime, volume serial number,
128-bit file ID and change time. It requires a filesystem that supplies
file IDs. If Windows reports a zero change time, MinTx also hashes the
file at each identity check. For `run.json` it reads through the locked
handle and checks that the path still refers to that file. Other platforms
use canonical paths for duplicate detection and rehash files at every
check, including resume.
On those platforms avoid hard links, which can have distinct paths.
Changes preserving all checked metadata can escape a metadata-only check. Replay
also compares the processed content. Checksums detect accidental damage.
They cannot authenticate a rewritten run.

The summary appears only after the map, ORFs, replay and all applicable
quantification totals pass validation. Unavailable marker data and inconclusive
biological estimates remain explicit. Stage time includes output hashing.
`resources.stage_total_us` sums committed stages, excluding startup, resume
checks and failed attempts. `assembly.startup_us` includes initial planning.
Peak memory is the process high-water mark (Linux or macOS, null elsewhere).
Resumed runs retain the original committed measurements.

See the [0.9.0 throughput and taxdump measurements](sample_scaling.md) for
reproduction commands and guidance on repeating the historical 0.8.0 study.

### Check resume across builds

This offline regression uses the tagged pairs from the short-study test
and one additional synthetic transcript. It checks that the graph changes,
each build accepts its own checkpoints and both cross-build resumes fail.

```bash
set -eu
work=$(mktemp -d)
export CARGO_TARGET_DIR="$work/target"
cargo build --locked --offline
cp "$CARGO_TARGET_DIR/debug/mintx" "$work/default"
cargo build --locked --offline --features mintx-v3/short-study
python3 -B scripts/check_sample_builds.py "$work/default" "$CARGO_TARGET_DIR/debug/mintx"
```

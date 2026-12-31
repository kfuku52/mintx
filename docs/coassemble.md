# One plant transcript catalog from several libraries

MinTx 0.12.0 builds one short-read graph across tissues of one plant
species for gene model comparison. Only technical runs share a library.
Transcript groups cannot establish gene loci or resolve paralogs.

## Freeze the inputs

Adapt `plant.json` to your inputs.

```json
{
  "schema": 1,
  "species": "Arabidopsis thaliana",
  "taxid": 3702,
  "libraries": [
    {
      "sample": "plant1-flower", "tissue": "flower", "library": "F",
      "library_type": "bulk-rna", "taxid": 3702, "layout": "PE",
      "orientation": "reverse", "trim": "auto", "input_bases": 0,
      "runs": [
        {"id":"F1","taxid":3702,"source":"fastq","left":"F1_R1.fq.gz","right":"F1_R2.fq.gz"},
        {"id":"F2","taxid":3702,"source":"fastq","left":"F2.fq.gz","interleaved":true}
      ]
    },
    {
      "sample": "plant1-leaf", "tissue": "leaf", "library": "L",
      "library_type": "bulk-rna", "taxid": 3702, "layout": "SE",
      "orientation": "forward", "trim": "off", "input_bases": 2000000000,
      "runs": [{"id":"L1","taxid":3702,"source":"fastq","left":"leaf.fq"}]
    },
    {
      "sample": "plant2-root", "tissue": "root", "library": "R",
      "library_type": "bulk-rna", "taxid": 3702, "layout": "PE",
      "orientation": "unstranded", "trim": "on", "input_bases": 0,
      "runs": [{"id":"R1","taxid":3702,"source":"fastq","left":"root_1.fq","right":"root_2.fq"}]
    }
  ]
}
```

* Schema 1 requires all root and library fields shown and nonempty
  arrays of objects. Unknown and duplicate keys fail. Array order is
  binding. No reranking or omissions. Keep the plan byte-identical.
  Use one positive integer TaxID. Verify species and tissue names.
  Blanks and missing-value placeholders fail.
* Sample, library and run IDs match `[A-Za-z0-9][A-Za-z0-9._-]*`. Library
  and run IDs are each unique ignoring case. Reusing a sample requires
  identical spelling and tissue.
* Runs require `id`, `taxid`, `source`. Supply regular local files with UTF-8
  paths, absolute or plan-relative. The plan assigns their biological IDs.
* `fastq` uses `left` for SE, and `left` plus `right` or `left` plus
  `"interleaved":true` for inward-facing PE. Plain, gzip and bzip2 work.
  Each run ends independently. Paired files need equal counts and matching
  normalized IDs. Slash and CASAVA labels must agree with mate position.
  Adjacent complementary labels on one normalized ID fail in SE, including
  at run and library joins in both full and budget-admitted streams.
* For a local archive use e.g.
  `{"id":"R1","taxid":3702,"source":"sra","left":"root.sra"}`.
  Use [local VDB](read_inputs.md#sra-setup) with .sra or .sralite files.
  VDB runs offline. Omit mate options. Spots define fragments. PE permits
  singletons but requires an intact pair per run. SE rejects paired spots.
  For Lite, use `auto` or `off`.
* For a public run use
  `{"id":"ERR123456","taxid":3702,"source":"accession"}`.
  Use uppercase SRR, ERR or DRR without paths or mate options. All sources
  can coexist. Require verified reads and a matching ENA or cached TaxID.
  Before transfer or repair, ENA, DDBJ and NCBI records, including
  auxiliary files for the run and losing offers, must agree on run ID, TaxID, layout and
  nuclear code 1. Duplicate keys fail. Cached codes save a lookup. Code
  outages preserve observed TaxIDs. NCBI allows one result and one SRA
  file per quality variant with mirrors. Multiple DDBJ FASTQ directories
  block fallback. Each nonempty ENA column (`fastq_ftp`, `fastq_bytes`,
  `fastq_md5`) must list one SE or two PE entries. An empty listing
  permits fallback.
* Declare local IDs and tissues independently of external names.
  Both `sample_accession` and
  `secondary_sample_accession` can carry a BioSample (`SAM…`) or an SRA
  sample (`SRS…`, `ERS…`, `DRS…`). Each sample may have one of each.
  `experiment_accession` binds one library. DDBJ metadata requires a
  matching run ID on the entry or file. A valid DRX FASTQ directory
  counts even if access is unavailable.
  Accessions must agree in both directions regardless of column order.
  Within a library, `library_name` must agree. Optional `library_strategy`
  and `library_source` require RNA-Seq and TRANSCRIPTOMIC respectively.
  Optional `instrument_platform` must agree per run and be ILLUMINA, DNBSEQ,
  BGISEQ, MGISEQ or ION_TORRENT. These three checks ignore case.
  Missing evidence leaves the plan authoritative. Verify tissue and protocol.
* `orientation` describes R1 or SE relative to the transcript. `forward`
  and `unstranded` preserve input orientation. After trimming, `reverse`
  reverse-complements SE with its qualities reversed, or swaps intact R1
  and R2 together with their qualities. An archive PE singleton retains
  its input orientation because the missing mate may be either end.
  The graph and abundance fit use both strands. These settings do not
  enforce strand-specific assignment.
* `trim` uses [sample preprocessing](sample.md) per run. Choose `off`,
  `auto` or `on`. Forced trimming needs per-base scores. If trimming drops
  a mate the whole fragment is dropped. `input_bases` is a nonnegative
  integer **pre-trim** budget per library. Zero means unlimited. Divide a
  positive budget evenly among its runs, giving the first runs one extra
  base each for the remainder. Take a whole-fragment prefix per run. Stop
  using fragments at the first that would exceed the share. There is no
  redistribution. Only admitted fragments inform quality sampling and
  trimming. Quality and mate validation continue to EOF.
  Each run must retain reads. Order and depth affect graph settings.

### Identity checks before trimming

Compare both full streams and budget-admitted prefixes, preserving read order.

| Unit | Rejected evidence |
| --- | --- |
| File | Reused path, link alias or identical file bytes |
| Run or ordered library | Same normalized FASTQ IDs, bases and qualities, including a shared mate. Identical PE ends require explicit complementary labels throughout |
| Within a library | Repetition across a run cut, one run against the rest in either run order, or a whole FASTQ run matching consecutive intact technical runs |
| Labeled SE | Ordered complementary IDs, including a whole library opposite consecutive whole libraries in either listing direction |
| Archive conversion | Same reads in spot order, SE matching a mate or singleton stream, or both PE ends even swapped. Two mixed archives must also match singletons when comparing by channel |

Normalization removes trailing `/1` or `/2` from first ID tokens. Across run
splits, omit names only for archive segments and scores only for Lite.
For example, `A | BC | AB | C | ABC` repeats the declared run `ABC`.
Incidental ID overlap alone is allowed. MinTx does not search arbitrary
subsets or permutations. Renaming, missing labels and changed scores can
conceal reuse.

## Assemble and quantify

Use a new output under an existing parent. Separate output, scratch,
lineage, cache, reads and VDB. For FASTQ alone leave `MINTX_VDB_LIBRARY`
unset. Coassembly skips native discovery.

For SRA (including local Lite), set one trusted absolute path, e.g.
`export MINTX_VDB_LIBRARY=/opt/ncbi/lib/libncbi-vdb.so.3` (Linux) or
`export MINTX_VDB_LIBRARY=/opt/ncbi/lib/libncbi-vdb.3.dylib` (macOS).
Avoid `$` in Linux paths and unset dyld search overrides on macOS.
Keep the path, decoder, trusted dependencies and `VDB_SCHEMA` stable.
Before loading, MinTx checks every symlink hop and rejects decoder
aliases of run cache entries and selected lineage files, including HMMs.
It checks the loaded image and never tries a second decoder.

```bash
mintx workflow coassemble --plan plant.json --quant -t 4 -o catalog
mintx workflow coassemble --plan plant.json --quant -t 4 -o catalog --resume
```

Only `--download` permits acquisition. Cache paths with `..` resolve
before inspection and repair. Skipped directories stay absent. Cache
directory symlinks must resolve before acquisition.

```bash
mintx workflow coassemble --plan public.json --sra-cache cache --quant -o cached
mintx workflow coassemble --plan public.json --sra-cache cache --download --quant -o acquired
mintx workflow coassemble --plan public.json --sra-cache cache --quant -o acquired --resume
```

Offline order is ENA, DDBJ, SRA. Before `run.json`, retry with `--download`
to reuse verified reads and repair taxonomy. Marker repairs stage payloads
until evidence is saved. Pinned `--resume` stays offline even with `--download`.
Use private Unix provider and run directories (0700) and regular files
without links, including metadata.
Keep `filereport.json`, `fastq.verified.json`, `*.sra.verified`,
`workflow-taxon.json`, `ena-taxonomy.json` and `workflow-identity.json`
where present. The last pins `run_accession`, sample, library, platform,
layout and taxon before transfer or code lookup. ENA's tax-id endpoint
checks only TaxID and nuclear code. Repair without `tax_id` pins valid
RUN identities but stops until ENA confirms the TaxID. Conflicts block
retries even for partial files and verified first mates. Identity alone
cannot confirm taxonomy.
New receipts store BioSample in `sample_accession` and SRA sample in
`secondary_sample_accession`. `library_layout` (SINGLE or PAIRED) constrains
archive fallback. `tax_id`, `taxId` and `taxid` become numeric `tax_id`.

Assembly uses eukaryotic short-read defaults and nuclear code 1. Use
`--orf-starts atg` (default) or `table`, `-k 0`
(automatic), `--min-len 150`, `--scratch-dir scratch` (existing directory),
`--max-memory 8G` (cooperative RSS limit), and `--gzip` (FASTA, GFA and TSV
filenames gain `.gz`, JSON stays plain). Add `--db-dir db --lineage viridiplantae_odb12`
for installed markers. Missing lineages fail. Excludes BAM, long reads,
hybrid, single-cell, small RNA, organelle codes and automatic taxonomy.

### Catalog contract

* `run.json` includes the schema, version, mode, original plan path and
  `plan_sha256`, `manifest` with resolved local paths, ordered `resolved`
  libraries and actual mate paths, options, taxonomy, selected database,
  `vdb` for archives, `files` stamps, `input_sha256` and `absent_inputs`.
  Input keys are absolute. Each library records `fastq_sha256` and/or
  `archive_sha256` by run ID for all decoded fragments. FASTQ digests also
  bind first-token IDs and mate labels. Assembly, quantification and
  resume check these digests through EOF, including excluded reads.
  Preserve this file, the original plan, all checkpoint
  files and `summary.json`. The latter repeats the plan as `provenance`.
* `assembly/full.fa` is the **one joint reference**. Standard assembly
  also writes `representatives.fa`, `map.tsv` (transcript, representative,
  length, orf_aa), `graph.gfa`, `filtered.fa`, `confidence.tsv` and
  `report.tsv`. `products/` contains the original `orfs.tsv`, `cds.fa`,
  `proteins.fa` and `contamination.tsv` using the [sample formats](sample.md).
  The marker stage reports unavailability when no lineage was requested.
* In `summary.json`, join `assembly.libraries[]` to the plan by `library`
  and each nested `runs[].run` to its run ID. Library totals include
  `retained_fragments`, `retained_reads`, `retained_bases`. Each run has
  quality mode, `sampled_fragments`, trimming, pair/singleton and drop counts,
  pre-trim `before` and post-trim `after` QC for the admitted prefix,
  `usage.limit_bases` (null for unlimited), `usage.available_bases`,
  `usage.excluded_fragments`, `usage.retained_pairs`, `usage.reverse` and
  `replay_sha256` over retained, oriented fragments. These counts precede
  graph clipping, correction and overlap consensus.
* With multiple libraries, `assembly.report` shows `mate_overlap=per_library`
  and sums the overlap and clipping counts. Both assembly and fitting learn
  inline tags, adapters and overlap mode per library across its technical
  runs. Automatic k and correction use a bounded joint prefix. The graph
  and correction spectrum are shared. Resume requires the same
  `fragment_clipping` policy (`per_library_post_overlap_v1`).
* `--quant` replays each library including all its technical runs on
  `assembly/full.fa`. The preprocessing reports and fragment totals must
  agree with assembly.
  `summary.json` maps `quantification[]` entries by sample, tissue and
  library to filenames and `fit` statistics. Numbering starts at 0001 in
  plan order. `quant/0001.transcripts.tsv` columns are `Name Length
  EffectiveLength TPM NumReads UniqueFragments AmbiguousFragments`.
  `quant/0001.groups.tsv` columns are `Name Length Isoforms NumReads TPM
  RepresentativeTPM RepresentativeFraction`. These are the ordinary
  [short-read estimates](quantification.md) and sums by **baseline** group.
  No pooled abundance is reported. Omitting `--quant` marks fit and replay
  validation `not_requested`. Quantify before retiring reads. Single-sample
  abundance consumers expect a different layout.

## Choose complete products

```bash
mintx workflow products --sample catalog --complete-fallback --prefix Ath --min-aa 50 -o models
```

Fallback also verifies ordinary finished short, long and hybrid samples.
For any retained archive set `MINTX_VDB_LIBRARY` to the recorded
`vdb.library_override`, or `vdb.library_path` for prior automatic discovery.
Ordinary `sample` discovery is unchanged.
Keep stages, plan, summary, manifest and references. Use the original
working directory for relative paths.
Raw reads may be deleted independently. Ordinary samples check file stamps.
Samples using VDB also replay surviving SRA, Lite and long BAM runs against
`replay_sha256` and check short-run QC offline. Changes to discarded bases
can go undetected. Write outside the sample, inputs and lineage.
Reserve all lineage candidates. Discovery follows `taxonomy.candidates`,
checking each versioned index before its unpacked directory. A new earlier match or a
first match after an original miss invalidates reuse. A missing taxdump
`merged.dmp` must remain absent.
Without the flag the [existing export](workflow_outputs.md#representative-cds-proteins-and-incomplete-predictions)
keeps its original files and choices. `--cds-only` conflicts with fallback.

Keep a complete baseline. Otherwise take the complete transcript in that
group with the most translated residues, then the longest transcript, then
the lexicographically smallest ID. Complete calls follow the saved code and
start policy, with the existing minimum of 100 amino acids. MinTx checks
strand, interval, length, start, terminal signal, translation and both saved
coding sequences for every complete call. Partial prediction uses the
separate `--min-aa` threshold. Partials can never win.

| File under `models/` | Contract |
| --- | --- |
| `representatives.cdna.fa`, `representatives.cds.fa`, `representatives.proteins.fa` | One matching triple per selected complete member |
| `isoforms.cdna.fa`, `isoforms.cds.fa`, `isoforms.proteins.fa` | Every complete member, including selected transcripts |
| `partial.cds.fa`, `partial.proteins.fa`, `partial.tsv` | Separate boundary predictions with the [usual fields](workflow_outputs.md#representative-cds-proteins-and-incomplete-predictions) |
| `groups.tsv` | `group baseline_representative final_representative product_id reason members complete partial` |
| `mapping.tsv` | One row per transcript with `product_id transcript group strand start end baseline_representative final_representative status partial_id` |
| `counts.json` | Group, replacement, selected, isoform and partial counts, options, source summary hash and output SHA-256 by filename |

FASTAs in each set share IDs in catalog order. Prefixes
use ASCII alphanumerics, period, underscore or hyphen. `--prefix Ath` makes
transcript `tx1` into product `Ath_tx1`. The full cDNA includes both UTRs
where present. A reverse call reverse-complements the whole cDNA, including
IUPAC ambiguity codes in UTRs. Ambiguities interrupt ORFs. CDS
includes its stop and protein starts with M and omits the terminal stop.
Map coordinates are 1-based inclusive on the original transcript including
the stop. Group and representative fields keep original unprefixed IDs.
The baseline representative names the group. A dot means absent.
Complete rows are `selected` or `complete_nonselected`. Other rows are
`partial_nonselected` or `uncalled_nonselected`. Use `partial_id` for partial
coordinates in `partial.tsv`. Group reasons are `baseline_complete`,
`alternate_complete`, `partial_only` (at least one partial and no complete
call), or `no_complete` (neither kind). Groups without complete calls have
no final coding representative. Empty FASTAs are valid for empty sets.

## Work after raw-read removal

Reuse a completed catalog offline for products, markers and annotation.
Keep the plan, receipts, original DB and VDB library. Only raw reads may be
absent. Write outside the catalog, inputs, cache and original scratch directory.

```bash
mintx workflow postprocess --catalog catalog --db-dir db --lineage viridiplantae_odb12 -o assessment
mintx workflow postprocess --catalog catalog --db-dir db --lineage viridiplantae_odb12 -o assessment --resume

mintx swissprot annotate --mode native --query catalog/assembly/full.fa \
  --genetic-code 1 --swissprot-fasta uniprot_sprot.fasta.gz \
  --no-auto-download-db --evidence-out hits.tsv.gz --bind-query
mintx workflow annotate --sample catalog --hits hits.tsv.gz \
  --mapping terms.tsv --source native-sprot-2026_01 -o functions
```

Substitute an installed versioned lineage. Marker assessment evaluates the
full and original representative catalogs, independent of coding selection.
It writes `markers/completeness.tsv` and `markers/markers.tsv` under its
own output, plus plan, checkpoint and summary. **MinTx estimates marker
recovery. Run BUSCO separately for official BUSCO results.** Use the exact stored query path
(including `.gz` for a compressed catalog) for the optional Swiss-Prot
search. Existing bound hits can be imported directly. The adjacent JSON
must bind the query bytes, alignment bytes and genetic code. See
[annotation evidence and mapping](workflow_outputs.md#re-annotate-a-finished-catalog)
for `terms.tsv` and `functions/` contracts.

### Verification, interruption and I/O

Duplicate JSON keys fail even in nested records. Each `stage.json` binds
the previous digest, output sizes and SHA-256, results and resource data.
Coassembly and marker `--resume` verify inputs, settings and stages under
lock. Only unfinished jobs can rebuild trailing stages. Gaps, damage,
changed DBs or inconsistent summaries fail. Coassembly resume needs all
reads and rechecks decoded archive reports.

After deletion, use saved-catalog commands. They verify the chain, summary,
provider records, references and retained reads. Coordinated metadata and
hash rewrites can evade checks. Keep sources and output parents stable.
Restore changed parent links before retrying. Products and annotation
publish once to a new directory. Retry with the same free name. Inspect
hidden staging directories before cleanup.

Preflight streams to EOF. Uneven run splits can require extra full
decodes for comparison. Each replay verifies its run digest.
Provider checks can add checksum passes. Assembly streams with bounded
joint and library look-ahead, plus normal graph and scratch costs.
Quantification rereads libraries and reference. Saved-catalog replay
hashes committed files and retained inputs. It decodes each remaining SRA
or Lite archive once offline and checks `archive_sha256` through EOF,
including excluded spots. Removing a symlink leaves its target subject
to verification. No decoder runs if all archives are absent.
Fallback scans the membership table twice and keeps IDs, group ranks and
per-sequence digests, streaming one transcript at a time. Annotation keeps
target lengths and hit evidence. Budget disk space for separate exports,
stage files and scratch.

## Local synthetic checks

See the [offline coassembly benchmark](coassemble_performance.md) for
release comparisons, peak memory measurements and input validation costs.

Run `tests/cli_accession.rs`, `tests/cli_accession_cache.rs`,
`tests/cli_coassemble.rs`, `tests/cli_v3.rs`,
`tests/cli_workflow.rs`, `tests/cli_workflow_batch.rs`,
`tests/cli_workflow_products.rs` and `tests/cli_workflow_qc.rs`.
Unix tests compile a VDB fixture.

```bash
export CARGO_TARGET_DIR="$(mktemp -d "${TMPDIR:-/tmp}/mintx.XXXXXXXX")"
cargo test --offline --locked --test cli_accession
cargo test --offline --locked --test cli_accession_cache
cargo test --offline --locked --test cli_coassemble
cargo test --offline --locked --test cli_v3
cargo test --offline --locked --test cli_workflow
cargo test --offline --locked --test cli_workflow_batch
cargo test --offline --locked --test cli_workflow_products
cargo test --offline --locked --test cli_workflow_qc
cargo fmt --all -- --check
cargo test --offline --locked --workspace --all-targets
cargo test --offline --locked --workspace --doc
```

After testing, remove only that temporary build directory.

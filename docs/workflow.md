# Bulk RNA workflows

Use `mintx workflow --help` to list commands and add `--help` after any
subcommand for options. Each `-o` below names a **new directory** under an
existing parent. Use `--resume` with `run`, `coassemble` or `postprocess` to
verify and continue an existing job. See [plant coassembly](coassemble.md)
for a joint catalog and later analyses without reads. Keep reads, references,
manifests, cache and outputs separate. Use regular local files and UTF-8 paths.
TSVs are tab-separated with a header and no quoting unless specified. Input
FASTA and TSV paths ending in `.gz` are decompressed. Sample and workflow
JSON files are plain. New workflow commands never evaluate shell fragments.
Standalone analyses stage results beside the requested directory and use
exclusive publication on Linux, macOS and Windows. A failed write can leave
a hidden `.mintx-in-progress-*` directory. Inspect its contents before
cleanup. The workflow avoids recursive deletion of unverified files.

For the next steps, see [workflow outputs and analysis](workflow_outputs.md).
It covers common-catalog quantification, R import, coding products, QC,
saturation, functional annotation and updated reports.

## Start with local libraries

For each sample prepare a [sample JSON](sample.md). Here is `leaf1.json`
for paired FASTQ. Read paths are relative to the manifest.

```json
{
  "sample": "leaf1",
  "library": "leaf1_polyA",
  "library_type": "bulk-rna",
  "layout": "PE",
  "taxid": 3702,
  "runs": [{"id": "lane1", "left": "leaf1_R1.fq.gz", "right": "leaf1_R2.fq.gz"}]
}
```

For a local archive use `{"id":"lane1","left":"lane1.sra"}` with its actual
layout and a local VDB installation. The same offline VDB, read ordering,
trimming, marker and [long and hybrid](sample.md#long-inserts-and-matched-hybrid-libraries)
contracts apply as in `sample`. The original `mintx sample` remains independent.
No annotation database is required.

```bash
mintx workflow run --manifest leaf1.json --estimate-only
mintx workflow run --manifest leaf1.json --taxdump taxdump -o one
mintx workflow run --manifest leaf1.json --manifest leaf2.json \
  --taxdump taxdump --db-dir db --gzip -t 4 -o batch
mintx workflow run --manifest leaf1.json --manifest leaf2.json \
  --taxdump taxdump --db-dir db --gzip -t 4 -o batch --resume
mintx workflow replay --manifest batch/0001.replay.json -o repeated
```

Use a frozen taxdump with `nodes.dmp`, `names.dmp` and optional `merged.dmp`.
Without one, supply both `--organism eukaryote --genetic-code 1` or the
appropriate organism and nuclear code. The shared options apply to every job.
Use `--orf-starts atg|table` for initiation, `--lineage NAME` with `--db-dir`
to override broad marker selection and `--require-markers` to fail if unavailable.
Other controls include `--contaminants controls.fa`, `--trim auto|on|off`,
`-k 31`, `--min-len 150`, `--max-memory 8G` and `--scratch-dir /local/scratch`.
Short runs use [sample preprocessing](sample.md#short-read-preprocessing)
with `--trim auto` by default. The adapter, polyG, Q20 and paired length
rules also apply to standalone `assemble` and `quant`. Use default trimming
and k for long-only libraries.

### Planning, failures and replay

Every run prints a JSON estimate per job on stderr before any acquisition or
assembly. `--estimate-only` stops there. These are uncalibrated short-read
planning assumptions. For local manifests the estimated base count B is the
sum of file sizes in bytes times 2 for gzip/bzip2, 4 for SRA/SRA Lite/BAM,
1 for plain fa/fasta/fna and 0.45 otherwise. Selection uses ENA base_count.
The model rounds up 512 MiB + 2B bytes of memory, 4B bytes of scratch and
5 + B/1,000,000 seconds. Unknown or tiny inputs trigger warnings. Actual
compression, threads, k, diversity, marker indexing, long-read clustering,
download and disk costs can dominate. These estimates impose no limits.

* `batch.json` freezes the ordered requests, cache path, version, executable
  SHA-256 and shared options. Jobs run sequentially in manifest or selection
  order. Each `0001/`, `0002/` and so on is a regular [sample output](sample.md).
  A failed job leaves its error in `status.json`. Other jobs continue and any
  failure gives a nonzero exit. Invalid selection entries (including duplicate
  fields, zero TaxID, zero depth, unsupported layout or a missing FASTQ mate)
  and repeated manifest paths keep their place and fail individually. An unreadable selection or invalid
  JSON array prevents planning. Status is updated after each job with `key`,
  `source`, `estimate`, `state`, `error` and `summary_sha256`. Reports verify the
  successful samples against the recorded summary digests. States are `pending`, `completed`,
  `resumed`, `verified` and `failed`. Keep `status.json.sha256.json` and
  `report.html.sha256.json` alongside their files. Each records the previous
  and proposed file hashes in `versions` (null for an absent file), with a
  checksum tied to the batch plan and filename. This permits interruption
  between publications while protecting unrelated report files. The runner
  checks the batch root against manifests, reads and reserved references,
  including absent `merged.dmp` and the lineage index tree through directory
  symlinks, before creating it. Conflicting destinations prevent the batch
  from starting. The runner records local file identities during planning and
  rechecks them as each job takes over its inputs. Network paths are rejected
  before filesystem lookup.
* Repeat the same request with `--resume`. The runner checks the plan,
  hashes local reads and manifests, and uses the sample checkpoint chain
  to verify completed files and skip committed stages. It can resume an
  interrupted prefix or retry a job that failed before planning. Changed
  committed inputs, parameters or corrupted results require a fresh directory.
* `0001.replay.json` contains `schema`, `job` and the canonical JSON SHA-256
  of `job`. Each successful job records `manifest`, `inputs_sha256`, `replay_sha256`, `short_reports`,
  `executable_sha256`, `options` and the full sample `provenance` from
  `run.json`, including resolved paths, file identities, taxonomy, selected
  lineage and reference digests, build version and VDB details when applicable.
  `replay` verifies the checksum, tool, reads and resolved plan and reruns the
  job locally. It publishes the new directory only after the regenerated
  provenance matches, including file identities. Preserve the exact
  executable, original local manifests,
  cached downloads, scratch directory and references at their recorded paths.
  Preserve indirect VDB dependencies separately. The `replay_sha256` map
  binds each run ID to the sample's retained short fragments (including
  available qualities) or long insert sequences. Replay checks these digests
  against the new assembly pass. The ordered `short_reports` array preserves
  the full preprocessing reports, including QC for clipped bases and discarded
  fragments. It is null for long-only samples. Replay checks the reports and
  the retained sequences. For SRA, replay and resume also decode
  reads offline to detect changed local dependencies even if the archive
  bytes are unchanged. Checksums detect damage and do not authenticate files.
* Open `report.html` locally. It summarizes short-read QC before and after
  preprocessing, long insert QC, assembly, coding, full and representative
  marker results, abundance, failures and resource counters. Short and hybrid
  distributions use short TPM, long-only uses CPM. Percentiles use the lower
  order statistic. Stage time excludes failed attempts and planning. Peak RSS
  is the process high-water mark where supported and may include earlier jobs.
  Missing measurements are unavailable. See [re-annotation and reporting](workflow_outputs.md#re-annotate-a-finished-catalog)
  for adding annotation rates.

## Discover, freeze and select runs

The following metadata sources contact the public ENA Portal. Replace example
accessions with the runs or study of interest. A list has one uppercase SRR,
ERR or DRR accession per line. `--runs` also accepts repeated arguments.

```bash
mintx workflow metadata --runs DRR016127,DRR028433 -o public
mintx workflow metadata --run-list accessions.txt -o list
mintx workflow metadata --project PRJNA123456 -o study
mintx workflow metadata --taxid 3702 -o species
```

Queries request `read_run` TSV with `limit=0`, in groups of up to 40 run IDs.
Study queries check both study accession fields. TaxID queries use exact
`tax_eq`, excluding descendants. Empty responses, HTTP errors, missing requested
runs, duplicate IDs, unexpected identifiers, malformed rows or responses over
512 MiB per request fail. There is no local top-N cutoff on retrieval.
Freeze `runs.tsv` for subsequent offline ranking. The service can change
between requests.

For offline work, `--input` accepts plain or gzip-compressed ENA TSV,
including a previous `runs.tsv`. Columns can appear in any order. Each
header must be unique, and every row must match the header width. The
reader trims surrounding whitespace from recognized values and recomputes
derived columns such as rank and score.
Here is a reduced example `frozen.tsv` with two local files for one run.

```tsv
run_accession	tax_id	study_accession	sample_accession	library_strategy	library_source	library_selection	library_layout	instrument_platform	base_count	left	right
ERR123456	3702	PRJEB12345	SAMEA123456	RNA-Seq	TRANSCRIPTOMIC	PolyA	PAIRED	ILLUMINA	3000000000	leaf1_R1.fq.gz	leaf1_R2.fq.gz
```

```bash
mintx workflow metadata --input frozen.tsv -o ranked
mintx workflow metadata --input frozen.tsv --select 1 -o picked
mintx workflow run --selection picked/selection.json --taxdump taxdump -o local
mintx workflow metadata --input study/runs.tsv --quality q30.tsv --select 2 -o approved
mintx workflow run --selection approved/selection.json --sra-cache cache \
  --taxdump taxdump -o downloaded
```

Only `--sra-cache` enables public resolution for a selected row lacking
local paths. It reuses [verified caches and provider selection](read_inputs.md)
and may download missing reads. The runner checks all selected local inputs
against each provider's run directory before acquisition.

A fresh public selection uses the usual [VDB discovery](read_inputs.md#sra-setup)
to check whether SRA is an option, even on a FASTQ cache hit. Keep native
libraries and their search paths trusted and separate from caches. A pinned
FASTQ resume skips discovery. For a single joint catalog, see
[coassembly and its explicit decoder requirements](coassemble.md#assemble-and-quantify).

A conflicting provider TaxID fails that job. This includes the TaxID in an ENA offer
when another source wins or the ENA transfer fails. Offline verification
also checks available run taxonomy records across provider caches.
For new DDBJ and SRA downloads the workflow can save the ENA run
accession and TaxID in `workflow-taxon.json` in the
provider run cache. They remain available for offline checks even if the
separate genetic-code request fails. When no provider TaxID is available, check
the selection's TaxID yourself. The local sample uses `0001.input.json`
with resolved file paths. Once written, these paths pin the provider.
On `--resume` the corresponding cache files and verification records must
still match. The runner checks them locally even if the sample was interrupted
before `run.json`. Separate `replay` needs no provider lookup.
Each selected run starts a separate job. To combine technical runs, review
their provenance and construct a single multi-run local sample manifest.

### Fields and ranking

* `runs.tsv` keeps these ENA fields in order. Frozen input requires
  `run_accession` and `tax_id` headers. Missing optional fields are blank.

```text
study_accession secondary_study_accession sample_accession secondary_sample_accession
run_accession tax_id scientific_name tissue_type dev_stage sample_title
library_strategy library_source library_selection library_layout instrument_platform
read_count base_count
```

* The next columns are `species_tax_id q30_fraction left right project biosample`.
  The first four are optional local input columns. Read paths resolve relative
  to the TSV. Use `left` alone for SE FASTQ or local SRA and both paths for PE
  FASTQ. A PE FASTQ with only `left` is excluded as `missing_fastq_mate`
  before selection. A single PE SRA archive remains eligible. The last two
  columns prefer secondary PRJ and SAM identifiers when present,
  otherwise retaining available primary accessions. Supply measured Q30 as
  the fraction of bases at or above Phred 30 in [0,1], either inline or in
  `--quality` TSV with columns `run_accession q30_fraction`. Unknown runs
  and duplicate measurements fail.
* Final columns are `group_taxid rank score components exclusions selected`.
  Use `metadata --taxdump taxdump --select 1` to select one run per species
  across strains and subspecies. MinTx follows merged IDs and walks to the
  species rank in one scan of nodes.dmp. Unresolved taxa are excluded.
  The run retains its input TaxID. Supplied species IDs must agree with the
  snapshot. Without this option, grouping uses a supplied species_tax_id
  or the exact tax_id, which can split a species. Blank TaxIDs are excluded. IDs and counts must be positive integers
  when present, with zero depth explicitly excluded.
* Eligible rows require transcriptomic RNA-Seq, SINGLE/SE or PAIRED/PE layout
  and ILLUMINA, DNBSEQ, BGISEQ, MGISEQ or ION_TORRENT. Title and selection
  keywords flag likely single-cell, small RNA and UMI protocols. Incomplete
  metadata can hide incompatible libraries. Check tissue, stage, library
  preparation, orientation, biological independence and study design yourself.
* Score = 25 for eligible PE or 20 for eligible SE, plus rounded
  `min(45, 3 log2(1 + bases / 10^6))`, plus one each for project, BioSample,
  scientific name, tissue, stage, selection, title, read and base counts,
  plus rounded `20 × measured Q30 fraction`. When bases are absent the depth
  proxy is 100 × read_count. Missing evidence earns no points and is marked
  unknown or missing. **Metadata alone gives no quality measurement.**
  Eligible runs precede excluded runs, then higher score wins, then accession
  ascending. The score is a prioritization heuristic.
* `selection.json` is empty unless `--select N` is supplied. It is an ordered
  array of eligible records with `run taxid layout left right bases`. Layout
  is SE or PE, paths are absolute or null and bases may be null. Review
  selections before acquisition. You can keep a subset of the records.

## Analyze the results

* [Compare libraries and import counts in R](workflow_outputs.md#compare-short-read-libraries-against-one-catalog)
* [Export representative products and partial ORFs](workflow_outputs.md#representative-cds-proteins-and-incomplete-predictions)
* [Check transcript confidence, contamination and saturation](workflow_outputs.md#confidence-taxonomic-flags-and-saturation)
* [Add Swiss-Prot terms and update the report](workflow_outputs.md#re-annotate-a-finished-catalog)

## Illustrative offline performance check

The baseline is the unmodified workflow tree
`18e0dde05a478a9b2271ab2dc9783ab8b0f86574` before optimization. It still
reported 0.9.2 and included workflow commands absent from the published
0.9.2 release. Both builds ran on Apple M2 Max, macOS 27.3.1, with
rustc 1.100.1 and Python 3.9.6.

The fixture has 51,200 frozen metadata rows across 800 taxa and 15,168
ordered 591-base transcripts with 7,584 representatives. Screening uses one
reference. Each build ran separately, with one warmup and five measured
runs per case. The table shows medians and changes relative to the baseline.

| Workflow | Files | Wall time in ms, baseline → 0.10.0 | Peak RSS in MiB, baseline → 0.10.0 |
| --- | ---: | ---: | ---: |
| `metadata --select 1` | 2 | 2843.15 → 94.37 (−96.7%) | 190.25 → 33.11 (−82.6%) |
| `qc` | 2 | 1174.19 → 54.75 (−95.3%) | 29.64 → 6.58 (−77.8%) |
| `qc` with screening | 2 | 1915.79 → 103.31 (−94.6%) | 30.11 → 6.62 (−78.0%) |
| `products` | 7 | 147.87 → 109.48 (−26.0%) | 44.55 → 10.19 (−77.1%) |
| `products --cds-only` | 1 | 130.42 → 102.19 (−21.6%) | 44.69 → 10.27 (−77.0%) |

Every run matched the baseline file count and digest for its case. The
digest covers every output filename and the SHA-256 of its exact bytes.
Wall time includes process startup and excludes fixture creation and hashing
of outputs. Peak RSS comes from the child process (bytes on macOS).

These synthetic runs did not alternate builds. Product timing ranges overlap
between builds, and reordered coding FASTAs can require more buffering.
Real catalogs and larger reference sets may give different results.

<details>
<summary>Reproduce offline and check all five digests (macOS, Bash, cached crates)</summary>

Run this block once from each source root. The script prints each case's
arguments, file count, digest, five (ms, MiB) pairs and medians. It checks
repeats against the warmup, then compares the counts and digests with the
baseline below. A successful `diff` prints nothing.

```bash
(
set -e
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export CARGO_NET_OFFLINE=true CARGO_INCREMENTAL=0 CARGO_PROFILE_TEST_DEBUG=0
export CARGO_TARGET_DIR="$work/target"
cargo build --release --locked
cat > "$work/check.py" <<'PY'
import pathlib,hashlib,sys,json,statistics as st,os,time,subprocess,tempfile
P=pathlib.Path
exe=P(sys.argv[1]).resolve()
dig=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
with tempfile.TemporaryDirectory() as tmp:
 os.chdir(tmp)
 plan=dict(taxonomy=dict(taxid=42,genetic_code=1),orf_starts="atg",mode="short")
 P("run.json").write_text(json.dumps(plan))
 stages={}
 def part(path,header,row):
  f=P(path); f.parent.mkdir(exist_ok=True)
  with f.open("w") as w:
   if header: print(header.replace(" ","\t"),file=w)
   for i in range(15168): print(row(i),file=w)
  stages.setdefault(f.parent.name,{"outputs":{}})["outputs"][f.name]={"sha256":dig(f)}
 seq=lambda i:"ATG"+"GGAGCC"*90+"AAA"*(5+i%4)+"CCC"*(10-i%4)+"TAA"
 for fn in ["assembly/full.fa","products/cds.fa"]:
  part(fn,"",lambda i:f">t{i}\n"+seq(i))
 part("products/proteins.fa","",lambda i:f">t{i}\nM"+"GA"*90+"K"*(5+i%4)+"P"*(10-i%4))
 part("assembly/map.tsv","transcript representative length orf_aa",lambda i:f"t{i}\tt{i|1}\t591\t196")
 part("products/orfs.tsv","transcript strand start end completeness genetic_code orf_starts aa uncertainty",lambda i:f"t{i}\t+\t1\t591\tcomplete\t1\tatg\t196\tpredicted")
 part("assembly/confidence.tsv","transcript length segments fragment_bridges mean_depth",lambda i:f"t{i}\t591\t1\t0\t{i%7}")
 part("quant/transcripts.tsv","Name Length EffectiveLength TPM NumReads UniqueFragments AmbiguousFragments",lambda i:f"t{i}\t591\t500\t{i%4}\t2\t2\t0")
 P("summary.json").write_text(json.dumps(dict(schema=1,validation=dict(catalog_map="matched"),provenance=plan,stages=stages)))
 P("ref.fa").write_text(">ref\n"+seq(0)+"\n"); P("labels.tsv").write_text("reference\ttaxid\tclass\nref\t42\tnuclear\n")
 with P("runs.tsv").open("w") as w:
  print("run_accession\ttax_id\tlibrary_layout\tlibrary_strategy\tlibrary_source\tinstrument_platform\tsample_title\tbase_count",file=w)
  for i in range(51200):print(f"ERR{i:07}\t{i%800+1}\tPAIRED\tRNA-Seq\tTRANSCRIPTOMIC\tILLUMINA\tleaf {i}\t1500000000",file=w)
 for args in ["metadata --input runs.tsv --select 1","qc --sample .","qc --sample . --references ref.fa --labels labels.tsv","products --sample .","products --sample . --cds-only"]:
  results=[]
  for it in range(6):
   with tempfile.TemporaryDirectory(dir=tmp) as t:
    out=P(t)/"out"
    start=time.perf_counter()
    p=subprocess.Popen([exe,"workflow",*args.split(),"-o",out],stdout=subprocess.DEVNULL)
    _,status,r=os.wait4(p.pid,0); elapsed=(time.perf_counter()-start)*1000
    p.returncode=os.waitstatus_to_exitcode(status); assert p.returncode==0
    checks={f.name:dig(f) for f in out.iterdir()}
    d=hashlib.sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest()
    if not it: gold=d
    else:
     assert d==gold
     results.append((round(elapsed,2),round(r.ru_maxrss/1048576,2)))
  print(args,len(checks),d,results,list(map(st.median,zip(*results))),flush=True)
PY
/usr/bin/python3 -B "$work/check.py" "$CARGO_TARGET_DIR/release/mintx" > "$work/results"
cat "$work/results"
sed 's/ \[.*$//' "$work/results" > "$work/digests"
diff -u - "$work/digests" <<'EXPECTED'
metadata --input runs.tsv --select 1 2 fa47eb0860a54ce35d223d15a1822f7146015457270135f73e4b57524f788c48
qc --sample . 2 0e169004dc5bd3adcd9b7f05f4f02235512daac7202445f4daba38c5597dc95a
qc --sample . --references ref.fa --labels labels.tsv 2 9c4a7ea13875ae98cc186b01ca4f8f760144ab87c138b854310fdd549664c2bc
products --sample . 7 7fef81c5920c0678cd9e8dfd7781ea4f3284bc430fd2dfde6e1ef99f9be46b05
products --sample . --cds-only 1 28e7004216eb70c19b6913746c34c667c8795f0fcd205a6903ac774de305b2db
EXPECTED
)
```

</details>

# Cycle771 component gene-group speedup

Cycle771 keeps the Cycle770 `MinTx_c{component}_g{gene_like_group}_i{isoform}`
ID semantics, but replaces the initial all-pairs grouping scan with indexed
candidate generation.

## Change

The grouping logic now uses two targeted union passes inside each component:

- shared-unitig pass: build a unitig-to-first-record index and union records as
  soon as a unitig is seen again
- sequence pass: build a 24-mer seed posting index and run the strict sequence
  grouping check only for records that share a seed

The strict sequence grouping check is unchanged:

- one sequence contains the other
- or the two sequences share an exact block of at least 200 bp

Short records and records containing non-ACGT bases skip seed indexing and fall
back to direct comparison, preserving the conservative Cycle770 behavior for
edge cases.

## Why this helps

Cycle770 could call containment and longest-shared-substring checks for every
record pair in a large component. Cycle771 makes the common case closer to the
number of observed shared unitigs and shared sequence seeds, while retaining the
same final grouping criteria.

## Verification

Commands run:

```text
cargo fmt --check
cargo test component_path_ids -- --nocapture
cargo test component_ -- --nocapture
cargo test
cargo build
mintx simulate + assemble smoke, component-paths mode
/usr/bin/time -p cargo test component_path_ids_handle_many_disjoint_records -- --nocapture
```

Results:

- `cargo test component_path_ids -- --nocapture`: 5 passed
- `cargo test component_ -- --nocapture`: 82 passed
- `cargo test`: 321 passed
- smoke assembly: 11 component-path records
- smoke ID pattern: all records matched `MinTx_c\\d+_g\\d+_i\\d+`
- smoke confidence TSV record IDs matched primary FASTA IDs exactly
- smoke tier FASTA IDs were a subset of primary FASTA IDs
- 128-record disjoint component test: passed, test body finished in 0.01 s

## Performance note

Cycle771 changes only component-path ID grouping metadata. Assembly sequence
selection is unchanged, so recall, chimeric rate, record count, runtime, and RAM
for full tool comparisons are expected to remain unchanged except for reduced
overhead when large components emit many component-path records.

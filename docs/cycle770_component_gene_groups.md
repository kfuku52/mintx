# Cycle770 component-path gene groups

Cycle770 makes the `g` field in component-path FASTA IDs reflect a conservative
gene-like subcluster inside each graph component instead of always emitting
`g1`.

The primary component-path output still uses Trinity-style IDs:

```text
MinTx_c{component}_g{gene_like_group}_i{isoform_candidate}
```

The `c` field remains the internal graph component id. The `g` field is assigned
within that component, and the `i` field is assigned within the component/group
pair.

## Grouping rule

Two output records in the same component are placed in the same gene-like group
when at least one of these conservative links is present:

- their unitig paths share a unitig
- one output sequence contains the other
- they share an exact sequence block of at least 200 bp

Disconnected records in the same graph component receive separate `g` numbers.
This is a reporting/metadata change only; it does not change sequence selection,
filtering, or assembly output content.

## Verification

Commands run:

```text
cargo fmt --check
cargo test component_ -- --nocapture
cargo test
cargo build
mintx simulate + assemble smoke, component-paths mode
```

Results:

- `cargo test component_ -- --nocapture`: 79 passed
- `cargo test`: 318 passed
- smoke assembly: 11 component-path records
- smoke ID pattern: all records matched `MinTx_c\\d+_g\\d+_i\\d+`
- smoke confidence TSV record IDs matched primary FASTA IDs exactly
- smoke tier FASTA IDs were a subset of primary FASTA IDs

## Performance note

Cycle770 changes component-path IDs and sidecar references only. It does not
alter assembled sequences, so recall, chimeric rate, record count, runtime, and
RAM are expected to be unchanged from the latest full tool comparison.

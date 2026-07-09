# Cycle769 Component-Path IDs

Cycle769 changes transcript-level component-path FASTA record IDs from the
global `MinTx_cpN` style to Trinity-like component and isoform IDs:

```text
MinTx_c{component}_g1_i{isoform}
```

- `c` is the graph component ID reported in `--component-confidence`.
- `g1` is the current provisional gene-like group within the component.
- `i` is the component-local transcript/isoform candidate index in output order.

The `g` field is fixed to `g1` in this first implementation. Future component
subclustering can split a graph component into multiple gene-like groups while
keeping the same ID shape.

The same ID is used by:

- primary `--primary-output-mode component-paths` FASTA records;
- sidecar `--component-paths` FASTA records;
- `--component-confidence` `record_id`;
- `--component-tier-prefix` hard/normal/soft FASTA records;
- internal-delete source record references in confidence/tier outputs.

Unitig IDs such as `MinTx_u1` and diagnostic candidate FASTA prefixes such as
`MinTx_bj` and `MinTx_s2s` are unchanged.

Verification:

- `cargo fmt --check`
- `cargo test component_ -- --nocapture`
- small simulated component-path smoke with `--component-confidence` and
  `--component-tier-prefix`; FASTA IDs and confidence `record_id` values matched
  and all matched `^MinTx_c[0-9]+_g1_i[0-9]+$`.

# ORF branching by default in v3

For eukaryotic short reads without `--long`, `mintx assemble` now runs the
existing ORF branch pass. Use `--no-orf-branches` for the previous catalog.
`--extend-orfs` remains opt-in and runs first. Prokaryotic, hybrid and
long-only defaults are unchanged. Eukaryotic hybrid runs still accept
explicit `--orf-branches`. The [Rust entry points](v3.md#rust-api) follow
the same policy when selecting defaults. Explicit `AssemblyOptions` retain
their Boolean semantics, including `false` for both passes in `Default`.

## Release verification, 2026-12-23

**All 34 assemblies matched** the [frozen TSV](evidence/v3_orf_default_comparison.tsv)
by sample and historical mode. Each check compared the SHA-256 of the full
FASTA, the number of headers and the report's output, branch and extension
counts. Every unbranched FASTA was a byte-for-byte prefix of its branched
counterpart. The 15 paired libraries comprised 11 plant and four fly inputs.

| New invocation | Historical mode | Exact matches | Records | Appended | Panel SHA-256 |
|---|---|---:|---:|---:|---|
| No ORF flags | `branch` | 15/15 | 233,492 | 153 | `9faa184e0ec57bb6aa271449a5c9072b4444d4087c5566a044293ac6af4b860e` |
| `--no-orf-branches` | `default` | 15/15 | 233,339 | 0 | `3064b184cf5e5c2eff00e6b5e1e151995a81507b79dce44dc445e26dfddc0f40` |

Each panel digest covers the 15 rows sorted by sample, using tab-separated
`sample`, historical `mode`, `outputs` and FASTA `sha256` with LF after each
row and no header. The observed and frozen digests agreed.

On SRR11214545, four additional runs checked explicit enablement and
extension. Both extension variants lengthened 14 records. The six runs
matched these four FASTA hashes.

| Flags | Historical mode | Records | Appended | SHA-256 |
|---|---|---:|---:|---|
| None or `--orf-branches` | `branch` | 24,988 | 37 | `229c93368c5cddccbb10cc4f26ee86f27dfa0f6ac6af368b298b852a958b463d` |
| `--no-orf-branches` | `default` | 24,951 | 0 | `9d06655694b38fe77afea6ff6e6beeaba5f8c9b7ff61b569547e094544242233` |
| `--extend-orfs` with or without `--orf-branches` | `both` | 24,985 | 34 | `d7e966087cedc086652dc1b18ff740a78c8e87a6c831455bfb49e01d2b5aabed` |
| `--extend-orfs --no-orf-branches` | `extend` | 24,951 | 0 | `61481bba308d62aba67a98d615e81bfb5a449565bb8c2c1b6dd9099bada68be0` |

Built with Rust 1.94.0 on arm64 macOS using a temporary target directory.
The release binary SHA-256 was
`54c6c40d810a71479b53321dfa7472e70030b6e25d8bb2f44a6bf0c917e29e70`.
Python 3.14.7 with `-BS` used [`libraries()`](../bench/orf_default_comparison.py)
only for paths. For each sample the concatenated compressed R1, compressed
R2 and `quant.sf` bytes matched `inputs_sha256`. Runs were serial with the
flags above and separate temporary outputs.

```sh
cargo build --release --locked --offline -j4 --bin mintx
"$CARGO_TARGET_DIR/release/mintx" assemble -1 "$R1" -2 "$R2" -t 4 $flags \
  -o "$fa" --report "$report" --scratch-dir "$tmp"
```

All 13 focused tests, 305 workspace tests and one doctest passed. Coverage
included a synthetic fork, paired, interleaved and single reads, ineligible
modes, conflicting flags, translation settings and report fields. Formatting
and Clippy passed. All nine earlier benchmark files retained their SHA-256.

```sh
cargo test --locked --offline --workspace --all-targets -j4
cargo test --locked --offline --workspace --doc -j4
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --locked --offline -j4 -- -D warnings
```

## Limits

The [historical comparison](v3_orf_default_comparison.md) found 29 extra
one-to-one matches at 90% and ten at 95% with branching. At 90%, F1 rose in
seven libraries and fell in eight as the catalog grew. The default favors
recovery while preserving existing records. These checks establish output
compatibility. They cannot validate each added isoform. Quantification and
representative selection can change. Timing and scoring were not repeated.

## Changed files

- `src/assembler.rs`, `crates/mintx-v3/src/lib.rs`
- `crates/mintx-v3/src/tests.rs`, `tests/cli_v3.rs`, `tests/cli_reads.rs`, `tests/cli_long.rs`
- `README.md`, `docs/v3.md`, `docs/v3_orf_branch_default.md`

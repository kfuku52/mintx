# Primary sources

- [Rust slice::windows](https://doc.rust-lang.org/std/primitive.slice.html#method.windows), inspected 2026-10-22. A window iterator is bounded by its source slice; the proposal derives its allowed slice from existing MinTx geometry predicates.
- Frozen baseline source: commit cdae89a3aa56bc2cda92ac84e33de74808d9d3a1, crates/mintx-v2/src/lib.rs::mate_maps_near_terminal. No published speedup is imported as a MinTx result.
- [Rust usize::saturating_sub](https://doc.rust-lang.org/std/primitive.usize.html#method.saturating_sub) documents the arithmetic primitive used to preserve allowed-start bounds; edge semantics are also checked against the frozen full scan.

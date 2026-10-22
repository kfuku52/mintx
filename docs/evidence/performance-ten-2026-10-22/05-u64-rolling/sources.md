# Primary sources

- Kazemi et al. (2022), *ntHash2: recursive spaced seed hashing for nucleotide sequences*, Bioinformatics 38(20):4812–4813, https://pubmed.ncbi.nlm.nih.gov/36000872/ ; DOI https://doi.org/10.1093/bioinformatics/btac564 . Motivation: exact incremental processing should avoid repeated per-window work. This prototype does not implement ntHash or inherit its reported speedups. MinTx already rolls exact two-bit keys; the hypothesis is that a native 64-bit path saves multiword operations on ARM64 for k<=32.
- Rust u64 reference, https://doc.rust-lang.org/std/primitive.u64.html . A 32-base two-bit key occupies 64 bits. The mask is u64::MAX at k=32 to avoid shifting by the type width; reverse-complement insertion shifts by at most 62 bits.
- Rust u128 reference, https://doc.rust-lang.org/std/primitive.u128.html . Public Canonical.bits remains u128, and the original u128 traversal is retained for k=33..63.
- Repository benchmark contract: /opt/benchmark/user/repos/mintx/.agents/skills/benchmark-performance/SKILL.md . Comparisons use the same source commit, release profile, inputs, thread count, and exact output checks.

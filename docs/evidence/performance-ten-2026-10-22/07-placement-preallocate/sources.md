# Primary sources

- [Rust Vec capacity/reallocation guarantees](https://doc.rust-lang.org/std/vec/struct.Vec.html): reserve a known count to avoid growing the vector while collecting windows. This is an allocation optimization, without changing lookup or sequence semantics.
- [Pibiri, Sparse and skew hashing of K-mers (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9235479/): context for compact exact dictionary representations. This proposal does not implement SSHash, and does not use that paper's performance numbers as evidence for MinTx. Full-text endpoint returned a browser challenge in this session.
- [benchmark-performance skill](/opt/benchmark/user/repos/mintx/.agents/skills/benchmark-performance/SKILL.md): repeated comparable runs, equivalent outputs, and explicit tradeoffs govern the evaluation.

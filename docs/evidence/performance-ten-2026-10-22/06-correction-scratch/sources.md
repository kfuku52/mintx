# Primary sources

- [Rust Vec capacity and reallocation](https://doc.rust-lang.org/std/vec/struct.Vec.html#capacity-and-reallocation): capacity can be reused for subsequent reads.
- [Vec::clear](https://doc.rust-lang.org/std/vec/struct.Vec.html#method.clear): removes elements while preserving allocated capacity.
- [slice::fill](https://doc.rust-lang.org/std/primitive.slice.html#method.fill): reset initialized scratch before reuse.

These API guarantees motivate the experiment; they do not establish a speedup. The correction algorithm, ranking, quality evidence, and anchor evidence were kept unchanged.

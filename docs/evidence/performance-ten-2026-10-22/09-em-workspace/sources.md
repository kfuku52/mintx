# Primary sources

- [Rust `mem::swap`](https://doc.rust-lang.org/std/mem/fn.swap.html): swaps owned buffers without deinitializing their contents. It permits swapping the current/next EM vectors without moving their heap elements.
- [Rust slice `fill`](https://doc.rust-lang.org/std/primitive.slice.html#method.fill): resets the reusable workspace before each iteration. This experiment preserves every arithmetic operation and its ordering.
- [Patro et al. Salmon, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5600148/): equivalence classes and iterative abundance inference provide relevant algorithmic context. This prototype does not implement Salmon or alter MinTx's model, equivalence classes, weights, or stopping criterion.

The literature motivates checking repeated inference work; it is not evidence that buffer reuse improves MinTx. The baseline source, frozen differential oracle, allocation microprobe, and complete assembly A/B provide the direct evidence.

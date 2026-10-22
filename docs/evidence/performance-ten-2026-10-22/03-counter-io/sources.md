# Sources for proposal 03

- Rust std::io::BufWriter official documentation: https://doc.rust-lang.org/std/io/struct.BufWriter.html — defaults currently 8 KiB; larger batched writes reduce underlying Write calls. Capacity is an empirical tradeoff rather than a universal improvement.
- Kokot M, Długosz M, Deorowicz S. KMC 3: counting and manipulating k-mer statistics (2017), doi:10.1093/bioinformatics/btx304. https://academic.oup.com/bioinformatics/article/33/17/2759/3796399 — its two-stage counter improves I/O and bin handling. This supports investigating external counter I/O, but does not predict the benefit or correct buffer size for MinTx. MinTx currently partitions by hash of canonical k-mer; this proposal does not implement KMC minimizer/signature partitioning.

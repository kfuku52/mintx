# Cycle912: gene-pure proper-mate ranking

Cycle911 showed that unphased count-one bubbles can expose additional partial
recoveries but do not generalize to long human and mouse transcripts. Cycle912
instead audits the existing count-two candidate set and finds that cross-gene
paths consume limited proper-mate output slots ahead of cleaner alternatives.

## Diagnosis

In Arabidopsis seed2, the `AT3G48330.2` candidate covers 782 of 788 bases in
one exact block. It is ranked 14th by proper-mate support, below the default
ten-path limit. Five higher-ranked candidates assigned to `MinTx_c0_g21`
contain explicit source members from `g32` or `g33`. The near-full candidate
uses only `g21` source records, a read unitig, and a graph bridge.

Increasing the quota would recover the candidate but previously added more
than 100 records per dataset. The ranking problem can instead be addressed
without changing candidate generation or output cardinality.

## Implementation

Proper-mate candidates are still grouped by their sequence-derived dominant
gene and ranked by the same ordered-pair support. Before support, the selector
now sorts by the number of explicit source path members belonging to another
gene-like group. Candidates with no foreign source member are considered
first; mixed-source candidates remain available if fewer than ten cleaner
paths exist.

Read unitigs and virtual bridges do not carry gene identity and are ignored by
this count. Orientation suffixes are removed before source-name lookup. This
keeps the rule local to existing MinTx gene assignments and does not inspect
truth, annotations, or species names.

## Six-dataset result

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 912 | gene-pure ranking | 1,922 | 0.026667 | 0.550000 | 0.817224 | 230 | 0.119667 | 238 | 0.999325 | 0.859560 |
| 909 | previous production | 1,922 | 0.026667 | 0.543333 | 0.809628 | 240 | 0.124870 | 248 | 0.999263 | 0.859626 |
| 912 | Trinity reference | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

The new ranking recovers two additional 90%-covered transcripts, one each in
Arabidopsis seeds 2 and 3. No dataset loses exact or 90% recovery. Record count
is unchanged, while chimeric and uncontained records both decrease by ten.
The aggregate 90% gap to Trinity narrows from five transcripts to three.

| Cycle | dataset | records | exact full | >=90% full | mean coverage | chimeric records | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 912 | Arabidopsis seed1 | 310 | 5 | 30 | 0.815545 | 48 | 53 |
| 912 | Arabidopsis seed2 | 313 | 0 | 27 | 0.791425 | 50 | 50 |
| 912 | Arabidopsis seed3 | 311 | 2 | 26 | 0.803565 | 49 | 52 |
| 912 | yeast seed1 | 309 | 1 | 30 | 0.842296 | 24 | 24 |
| 912 | yeast seed2 | 346 | 0 | 26 | 0.824380 | 32 | 32 |
| 912 | yeast seed3 | 333 | 0 | 26 | 0.826132 | 27 | 27 |

## Human and mouse holdout

The fixed ranking is evaluated on GENCODE human and mouse seeds 2 and 3.

| Cycle | variant | truth | records | exact full | >=90% full | mean coverage | chimeric records | chimeric rate | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 912 | gene-pure ranking | 200 | 335 | 11 | 22 | 0.248588 | 105 | 0.313433 | 132 |
| 909 | previous production | 200 | 335 | 11 | 22 | 0.245459 | 109 | 0.325373 | 136 |

Exact and 90% recovery remain unchanged. Mean coverage improves overall,
chimeric records decrease by four, and uncontained records decrease by four.
Human seed2 and seed3 are metric-identical to Cycle909. Mouse seed2 changes
mean coverage by -0.000283 with no other tracked change; mouse seed3 raises
mean coverage from 0.212973 to 0.225770 and removes four chimeric records.

## Remaining exact gap

The recovered `AT3G48330.2` record remains six terminal bases short, so exact
full recovery is unchanged at 8/300 versus Trinity's 11/300. At its left
terminal, the correct read-graph predecessor has count 11 but a competing base
has count 17. The next cycle must therefore handle a small terminal bubble;
raising support thresholds or following the majority branch would choose the
wrong sequence.

## Verification

- All 359 Rust tests pass, including an orientation-aware mixed-source path
  test.
- Six simulator evaluator tests pass.
- Three release runs emit byte-identical FASTAs with SHA-256
  `9765e0aea5a30e7238b05ba3a7b28b4dc0a0abb9aedf8968bc316f547caf3da0`.
- The three-run degraded Arabidopsis seed1 median is 4.37 seconds and
  74,174,464 bytes peak RSS.
- `cargo fmt --check` and `git diff --check` pass.

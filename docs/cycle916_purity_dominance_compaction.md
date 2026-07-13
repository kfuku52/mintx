# Cycle916: purity-dominance compaction

Cycle915 reached Trinity parity at exact and 90% one-record recall, but emitted
1,915 records versus Trinity's 320. Cycle916 starts the compaction work by
removing mixed-source component-spanning paths only when a cleaner path set
already contains their sequence evidence.

## Diagnosis

The six-dataset output contains 309 gene-like groups but 1,915 records. The
inflation therefore comes mainly from the 6.20 records retained per group, not
from a six-fold excess of output genes. Proper-mate selection is the largest
source: it can add ten candidates per group after the continuous-full selector
has already retained materialized paths.

Several direct compaction rules lose the records that phase shared transcript
k-mers into a continuous isoform:

| Cycle | prototype | records | exact full | >=90% one-record | mean coverage | k-mer recall | decision |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 916 | global novelty target 320 | 320 | 7 | 139 | 0.679487 | 0.853582 | reject |
| 916 | proper-mate cap 9 | 1,861 | 10 | 165 | 0.811214 | 0.859680 | reject |
| 916 | reject every foreign source | 1,834 | 10 | 164 | 0.805482 | 0.856719 | reject |
| 916 | allow one foreign source | 1,903 | 11 | 168 | 0.817528 | 0.858654 | reject |
| 915 | previous production | 1,915 | 11 | 168 | 0.818279 | 0.859680 | baseline |

The 320-record novelty result confirms that k-mer set cover is not a valid
isoform selector. Alternative phases often have nearly identical k-mer sets.

## Implementation

Proper-mate candidates now have two default guards:

- at most two explicit source records may belong to another MinTx gene-like
  group;
- a candidate at that limit must add at least one canonical k-mer relative to
  cleaner records already selected in the same output gene.

The second rule is deliberately gene-local. A repeated k-mer in an unrelated
gene cannot suppress a low-expression candidate. Only genes that actually
have a boundary candidate build a compact sorted k-mer vector. Accepted
candidate vectors are merged in sorted order, avoiding a persistent hash table.

The CLI exposes both controls:

```text
--component-spanning-proper-mate-max-foreign-sources 2
--component-spanning-proper-mate-boundary-min-novel-kmers 1
```

Setting the foreign-source limit to `usize::MAX` and boundary novelty to zero
reproduces the Cycle915 FASTA byte-for-byte.

## Six-dataset result

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | tool / variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 916 | MinTx purity dominance | 1,906 | 0.036667 | 0.560000 | 0.818279 | 230 | 0.120672 | 240 | 0.999314 | 0.859680 |
| 915 | MinTx previous | 1,915 | 0.036667 | 0.560000 | 0.818279 | 235 | 0.122715 | 245 | 0.999314 | 0.859680 |
| 916 | Trinity reference | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Cycle916 removes nine records while preserving every tracked recall, coverage,
and k-mer metric at the reported precision. Five removed records are chimeric
and uncontained. The chimeric rate decreases from 0.122715 to 0.120672.

| Cycle | dataset | records | exact full | >=90% full | mean coverage | chimeric records | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 916 | Arabidopsis seed1 | 309 | 6 | 30 | 0.815600 | 48 | 53 |
| 916 | Arabidopsis seed2 | 313 | 1 | 27 | 0.791577 | 51 | 52 |
| 916 | Arabidopsis seed3 | 307 | 3 | 27 | 0.806709 | 48 | 52 |
| 916 | yeast seed1 | 306 | 1 | 30 | 0.842296 | 24 | 24 |
| 916 | yeast seed2 | 344 | 0 | 26 | 0.824380 | 32 | 32 |
| 916 | yeast seed3 | 327 | 0 | 28 | 0.829115 | 27 | 27 |

## Holdout and resources

GENCODE human and mouse seeds 2 and 3 retain 11/200 exact, 22/200 at 90%,
and mean coverage 0.248588. Records decrease from 334 to 332, while chimeric
and uncontained records decrease from 105/132 to 103/130.

Three interleaved Arabidopsis seed1 runs with the final release binary give:

| Cycle | variant | median seconds | median peak RSS bytes | output SHA-256 |
| ---: | --- | ---: | ---: | --- |
| 916 | purity dominance | 4.07 | 73,990,144 | `bae43cb50bae4ff6c874954c8652586e152ee69487ec5c83feb19e4da5a1c0ba` |
| 916 | same binary, guards disabled | 4.35 | 73,228,288 | `31ba8d8665b9653264d8d2992ed1d183f4e587e47be580cddb8cb97bba4e191b` |

The runtime difference favors the guarded run in this sample. Peak RSS differs
by 0.76 MB and remains below 74 MB. Three guarded outputs and all six final
panel reruns are byte-identical.

## Verification

- all 362 Rust tests pass, including foreign-source and boundary-novelty cases;
- `cargo fmt --check` and `git diff --check` pass;
- all six final release FASTAs are byte-identical to the evaluated FASTAs;
- disabling both guards reproduces Cycle915 Arabidopsis seed1 byte-for-byte;
- the four human/mouse holdouts preserve exact, 90%, and mean coverage.

## Decision

Promote the gene-local purity-dominance guard as the Cycle916 default. This is
a quality-neutral first compaction step, not completion of the 320-record
target: MinTx still emits 5.96 times as many records as Trinity.

The next cycle should score support across every candidate junction, rather
than counting whether any proper mate supports the candidate. A compact
junction-coverage bitmap can distinguish continuously phased transcript paths
from recombinations that share the same k-mer set. Selection can then retain
one path per supported phase and backfill only junction-distinct alternatives.

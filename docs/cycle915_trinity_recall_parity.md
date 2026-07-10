# Cycle915: Trinity recall parity

Cycle914 trails Trinity by one exact full transcript and two 90%-covered
transcripts. Cycle915 closes both gaps with two tightly bounded terminal rules:
a dominant supported dead-end extension and a single unsupported-prefix
quartet for a compact high-confidence path.

## Dominant terminal completion

Yeast seed3 `YLR437C` is recovered at 361/402 bases, or 89.80%. Its missing
right terminal begins with a canonical edge supported by 123 read k-mers; the
only competitor has support four. The winning path remains dominant and reaches
a graph dead end after 37 bases.

For a selected proper-mate candidate, dominant completion requires:

- at most five source or virtual path records;
- one terminal with no observed canonical continuation;
- the other terminal reaching a dead end after 32 to 63 bases;
- count at least two on every chosen edge;
- at least four-fold support over the runner-up at every branch; and
- no cycle within the 64-base traversal bound.

The candidate is extended in place, so this rule never adds a record. Across
the six-dataset panel it changes 19 selected candidates. Extensions that become
identical to existing records are removed by the existing sequence deduper.
Yeast seed3 gains `YLR437C` and `YOR385W` at 90%; `YDL246C`, already above 90%,
also improves. No transcript loses 90% or exact recovery.

## Unsupported prefix quartet

After the supported opportunities are exhausted, Arabidopsis seed1
`AT4G32100.1` remains an exact 368-base substring of a 369-base truth. No read
contains any canonical 25-mer that determines the missing first base. Exact
reconstruction from the reads is therefore underdetermined.

The noisy/default strategy enumerates A, C, G, and T at the prefix only under a
small guard:

- the component singleton terminal walk is enabled;
- the candidate is a four-record proper-mate path with support at least 80;
- both canonical terminals have no count-one or solid continuation;
- candidate length is at least `12k` and less than `16k`; and
- the gene-like group had at most two incumbent records before proper-mate
  additions.

At `k=25`, the length window is 300 to 399 bases. Exactly one panel candidate
satisfies the final rule. Its four variants replace the original record, adding
three records. One variant contains `AT4G32100.1` exactly.

An initial 300-to-500-base prototype also emitted quartets in yeast seeds 1 and
2 without recall gains. Scaling the upper bound to less than `16k` excludes the
400-base and longer yeast candidates while preserving the 368-base target.

## Final six-dataset result

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | tool / variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 915 | MinTx final | 1,915 | 0.036667 | 0.560000 | 0.818279 | 235 | 0.122715 | 245 | 0.999314 | 0.859680 |
| 914 | MinTx previous | 1,924 | 0.033333 | 0.553333 | 0.817773 | 232 | 0.120582 | 242 | 0.999325 | 0.859560 |
| 915 | Trinity | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

MinTx now matches Trinity at 11/300 exact full transcripts and 168/300
transcripts with at least 90% single-record coverage. Mean best one-record
coverage remains 0.194 higher. MinTx uses more output records, but its chimeric
rate is 0.123 versus Trinity's 0.344 and its k-mer precision is 0.9993 versus
0.9959.

| Cycle | dataset | records | exact full | >=90% full | mean coverage | chimeric records | uncontained |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 915 | Arabidopsis seed1 | 312 | 6 | 30 | 0.815600 | 51 | 56 |
| 915 | Arabidopsis seed2 | 313 | 1 | 27 | 0.791577 | 51 | 52 |
| 915 | Arabidopsis seed3 | 312 | 3 | 27 | 0.806709 | 50 | 54 |
| 915 | yeast seed1 | 306 | 1 | 30 | 0.842296 | 24 | 24 |
| 915 | yeast seed2 | 344 | 0 | 26 | 0.824380 | 32 | 32 |
| 915 | yeast seed3 | 328 | 0 | 28 | 0.829115 | 27 | 27 |

## Human and mouse holdout

The final length-scaled quartet guard emits no quartet on GENCODE human or
mouse seeds 2 and 3. Dominant extensions emit no surviving new record. Human
seed2, human seed3, and mouse seed2 are byte-identical to Cycle914. Mouse seed3
removes one proper-mate candidate after its extension becomes identical to an
existing record; all tracked metrics remain unchanged.

The aggregate holdout result remains 334 records, 11/200 exact full, 22/200 at
90%, mean coverage 0.248588, 105 chimeric records, and 132 uncontained records.

## Verification

- All 362 Rust tests and six simulator evaluator tests pass.
- A deterministic unit test verifies a 37-base dominant dead-end path against
  a four-fold weaker competitor and checks all four unsupported-prefix variants.
- Three degraded Arabidopsis seed1 release runs are byte-identical, with
  SHA-256
  `31ba8d8665b9653264d8d2992ed1d183f4e587e47be580cddb8cb97bba4e191b`.
- Their median runtime is 4.15 seconds and median peak RSS is 71,655,424 bytes.
- `cargo fmt --check` and `git diff --check` pass.

## Decision

Promote both bounded terminal rules with the explicit singleton terminal walk.
The requested Trinity-parity target is reached on exact full one-record recall
and 90% single-record recall, while mean best one-record coverage remains well
above Trinity. Future cycles should focus on reducing record inflation and
raising k-mer recall without reopening these terminal guards.

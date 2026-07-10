# Cycle914: long read-thread terminal completion

Cycle913 leaves two recurring Arabidopsis partials with the same missing
161-base prefix. The truth path is fully represented by canonical read k-mers:
seed2 has two branch events and seed3 has one. This cycle extends only simple
read-thread paths whose graph topology supplies a long terminal dead end.

## Diagnosis

For `AT3G48330.1`, MinTx emits an exact suffix beginning at truth position 161
in both Arabidopsis seeds 2 and 3. The seed3 record is a two-record read-thread
path. Starting at its missing prefix terminal, the canonical graph has two
alternatives: one reaches a dead end after 173 bases and one remains active at
the 192-base inspection cap. One variant contains the complete truth.

The equivalent component-spanning candidate is not a useful selector target:
its source members belong to `g18`, sequence containment assigns it to `g13`,
and its proper-mate support is only 79. The already selected read-thread record
contains the required interior and avoids expanding the proper-mate quota.

## Implementation

Long canonical terminal completion is separate from the eight-base Cycle913
bubble. It runs only on final records marked `read_thread_path=1` and requires:

- at most three source path records;
- exactly one terminal with two to four canonical count-two paths;
- at most two branch events across 192 inspected bases;
- every branch to have at least 20% of the strongest branch's first-edge
  support;
- at least one path that travels 128 bases and then reaches a graph dead end;
  and
- an opposite terminal that reaches a unique dead end within eight bases,
  allowing at most one singleton edge.

All accepted long paths are emitted and replace the original partial, adding
one to three records per eligible path. Cycles and path-set growth above four
are rejected. The completion is enabled only with the existing component
singleton terminal walk option.

## Rejected broader prototype

Applying the same long completion to proper-mate candidates is not safe.
Arabidopsis seed2 emitted three variants without an exact gain and lowered mean
coverage. Arabidopsis seed3 also expanded an unrelated proper-mate path. Long
completion is therefore restricted to selected read-thread paths.

Requiring only a long cap-reaching path also identifies an unrelated
Arabidopsis seed3 path with a 44-base dead end and a yeast seed2 path whose two
alternatives both merely reach the cap. Requiring a dead-end path of at least
128 bases removes both while retaining `AT3G48330.1`.

## Six-dataset result

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 914 | long read-thread completion | 1,924 | 0.033333 | 0.553333 | 0.817773 | 232 | 0.120582 | 242 | 0.999325 | 0.859560 |
| 913 | short terminal bubble | 1,923 | 0.030000 | 0.550000 | 0.817249 | 231 | 0.120125 | 240 | 0.999325 | 0.859560 |
| 914 | Trinity reference | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

Only Arabidopsis seed3 changes. Exact full recovery rises from 2 to 3, 90%
recovery from 26 to 27, and mean coverage from 0.803565 to 0.806709. The gain
costs one record and one chimeric record; uncontained records increase by two.
The other five panel FASTAs are metric-identical to Cycle913.

Aggregate exact recovery is now 10/300 versus Trinity's 11/300. The 90% result
is 166/300 versus Trinity's 168/300. Mean best one-record coverage remains much
higher than Trinity, while MinTx retains a substantially lower chimeric rate.

## Human and mouse holdout

No final read-thread path satisfies the long-dead-end rule on GENCODE human or
mouse seeds 2 and 3. All four FASTAs are byte-identical to Cycle913. Their
aggregate remains 11/200 exact full, 22/200 at 90%, mean coverage 0.248588,
105 chimeric records, and 132 uncontained records.

## Verification

- All 361 Rust tests and six simulator evaluator tests pass.
- A deterministic long-terminal unit test constructs one 130-base dead-end
  branch and one 192-base continuing branch and verifies both variants.
- Three degraded Arabidopsis seed1 release runs are byte-identical to Cycle913,
  with SHA-256
  `9765e0aea5a30e7238b05ba3a7b28b4dc0a0abb9aedf8968bc316f547caf3da0`.
- Their median runtime is 4.27 seconds and median peak RSS is 75,628,544 bytes.
- `cargo fmt --check` and `git diff --check` pass.

## Next target

Trinity parity now requires one additional exact transcript and two additional
90%-covered transcripts. The remaining opportunities should be audited for
selected simple paths with one-sided 120-to-300-base deficits, but the
long-dead-end rule should remain fixed rather than expanding the 192-base cap.

# Cycle913: canonical terminal bubble completion

Cycle912 promotes a six-base-short `AT3G48330.2` candidate into the proper-mate
top ten. Its directional read-unitig graph is already at a dead end, but the
orientation-collapsed read k-mer graph contains the missing terminal sequence.
This cycle completes that narrowly defined terminal bubble without globally
relaxing the component graph.

## Diagnosis

The selected candidate is an exact interior substring of the 788-base truth:
it lacks four bases on one side and two on the other. In the canonical k-mer
graph, one terminal follows a count-two edge and one final singleton edge to a
dead end. The other terminal has two supported branches with first-edge counts
17 and 11. The lower-count branch contains the missing truth sequence, so
majority voting would be wrong.

Extending the lower branch by four bases and the fixed side by two bases makes
the truth a contiguous substring. The branch continues beyond the biological
boundary, but exact-full evaluation requires complete containment rather than
an exact record boundary.

## Implementation

Canonical terminal bubble completion runs only after proper-mate selection and
only when all of these conditions hold:

- the component-spanning singleton terminal walk is enabled;
- the candidate has no source member assigned to another gene-like group;
- its materialized path has at most three source or virtual records;
- one terminal reaches a dead end within eight bases through solid edges and
  at most one singleton edge;
- the other terminal has exactly two paths, at most one branch event, and no
  cycle within eight bases; and
- the weaker first branch has at least 50% of the stronger branch's k-mer
  count.

Both local branch variants replace the unextended selected candidate. This
adds one record for an eligible bubble. Count-one canonical k-mers are retained
in a compact set only while this opt-in selector is active; count-two candidate
generation remains unchanged.

## Scope guard

An initial prototype allowed paths of any record count. It emitted six variants
from three 5-to-8-record paths in Arabidopsis seed1, gained no exact or 90%
recovery, and added three chimeric records. Restricting completion to paths with
at most three members removes all seed1 variants while retaining the useful
seed2 bubble. This fixed guard is used for all final panel and holdout results.

## Six-dataset result

All rows aggregate Arabidopsis and yeast seeds 1 to 3, with 300 truth
transcripts.

| Cycle | variant | records | exact full 1-record | >=90% single-record full | mean best 1-record coverage | chimeric records | chimeric rate | uncontained | k-mer precision | k-mer recall |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 913 | terminal bubble completion | 1,923 | 0.030000 | 0.550000 | 0.817249 | 231 | 0.120125 | 240 | 0.999325 | 0.859560 |
| 912 | gene-pure ranking | 1,922 | 0.026667 | 0.550000 | 0.817224 | 230 | 0.119667 | 238 | 0.999325 | 0.859560 |
| 913 | Trinity reference | 320 | 0.036667 | 0.560000 | 0.624426 | 110 | 0.343750 | - | 0.995871 | 0.924182 |

`AT3G48330.2` raises exact full recovery from 8/300 to 9/300. No dataset loses
exact or 90% recovery. The gain costs one record and one chimeric record; both
emitted variants are classified as uncontained, raising that count by two.
The exact gap to Trinity narrows from three transcripts to two, while the 90%
gap remains three.

Only Arabidopsis seed2 changes. Its records move from 313 to 314, exact full
from 0 to 1, mean coverage from 0.791425 to 0.791577, chimeric records from 50
to 51, and uncontained records from 50 to 52. The other five panel outputs are
metric-identical to Cycle912.

## Human and mouse holdout

No terminal bubble satisfies the final guard on GENCODE human or mouse seeds 2
and 3. All four FASTAs are byte-identical to Cycle912, so their aggregate
result remains 11/200 exact full, 22/200 at 90%, mean coverage 0.248588, 105
chimeric records, and 132 uncontained records.

## Verification

- All 360 Rust tests and six simulator evaluator tests pass.
- The targeted terminal-bubble unit test constructs a fixed singleton dead
  end and two close-support eight-base branches and verifies both variants.
- Three degraded Arabidopsis seed1 release runs are byte-identical to Cycle912,
  with SHA-256
  `9765e0aea5a30e7238b05ba3a7b28b4dc0a0abb9aedf8968bc316f547caf3da0`.
- Their median runtime is 4.03 seconds and median peak RSS is 69,472,256 bytes.
- `cargo fmt --check` and `git diff --check` pass.

## Next target

Trinity still leads by two exact transcripts and three 90%-covered transcripts.
The next audit should inspect the remaining one-sided 120-to-171-base terminal
deficits separately from exact-block deficits. The eight-base bubble mechanism
must remain bounded and should not be widened to those long missing regions.

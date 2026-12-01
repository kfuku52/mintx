# Cycle 1006: benchmarkable terminal refinement

Cycle 1006 takes the queryable local-evidence substrate from an observational
audit to an explicitly opt-in assembly experiment. It also records a negative
result: the final-graph terminal continuation hypothesis does not produce a
certifiable patch on either fixed real-RNA panel and must not be promoted.

## Experimental application boundary

The standalone v2 binary now accepts:

```text
--read-store DIR
--active-regions TSV
--apply-active-regions
```

The main CLI exposes the corresponding `--v2-*` flags. Application requires
both sidecars and remains disabled by default.

Every `certified_active` row becomes a typed terminal patch containing its
oriented primary unitig, consensus extension, and exact physical-pair
support. A patch can extend only a primary inference path whose suffix is that
oriented terminal, or whose prefix is the reverse orientation. Prefix
extensions are reverse-complemented before insertion. Low-k and adaptive
candidates have their foreign graph paths cleared before this stage and
cannot be patched accidentally.

Applied support updates pair support but does not invent a new path, tier, or
abundance. The report separates:

- certified regions;
- distinct patches actually used;
- extended records and bases; and
- audit and application time.

The active-region TSV remains evidence provenance. With application enabled,
its header says `patch_application_enabled=true` and delegates the actual
change result to the run report.

## Error-tolerant mate placement

The carrier read still needs a unique exact terminal anchor of
`max(2 * primary_k, 2 * seed_k)`, exact placement at the graph boundary, at
least one primary-k overhang, high extension quality, and a novel extension.

The upstream mate no longer has to match the graph context over its entire
length. Instead, sampled exact `2 * primary_k` anchors must:

1. be unique in the bounded nonbranching corridor;
2. agree on one read-to-context diagonal;
3. produce a nonempty unique-k-mer graph thread contained in that corridor;
4. end before the terminal anchor; and
5. satisfy the bounded fragment geometry.

This tolerates raw sequencing errors outside the exact anchor without
relaxing carrier identity, graph-path uniqueness, or pair geometry.

## Fixed-panel result

The relaxed mate placement increased proper-mate witnesses but did not reach
the independent-support gate:

| Panel | Strict proper-mate pairs | Relaxed proper-mate pairs | Witnessed regions | Maximum pairs/region | Certified | Applied |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 100k pairs | 174 | 268 | 267 | 2 | 0 | 0 |
| 1M pairs | 1,269 | 2,077 | 2,066 | 2 | 0 | 0 |

At 100k, the only region with two witnesses had competing extension prefixes.
At 1M, ten of the eleven two-witness regions had competing prefixes and the
remaining region lacked an independent start bin. Lowering the support
threshold would therefore remove a real ambiguity guard rather than recover a
well-supported patch.

Both assemblies retain their fixed SHA-256 values:

- 100k: `c5cafaf43398b78ed5ff4a14950fea1cac3e43ad2f4d35dee159e6375e8d2274`
- 1M: `bda8a59cb696ad572011694e7ea5771e18e113f6adbb762934dbb4b588c0c7e0`

Because the FASTAs are byte-identical, every downstream accuracy metric is
also unchanged for this experiment.

## Additional accession check in 0.3.7

The acceptance case is a uniquely anchored terminal with independent proper pairs supporting the same novel extension, followed by a matching primary path end. The regression `certified_active_patches_extend_only_matching_primary_path_ends` exercises application of a certified patch. On the separately collected 100,000-pair DRR001624 subset, v2 balanced (four threads) emitted 1,895 records with application off. Enabling the read store, active-region TSV and patch application certified and applied zero patches. Both FASTAs had SHA-256 `5168dad7b25ed1e72971d77c839cbd7cfa59702310629ea7cd29d23b36e806de`. The gzip mate hashes were `6a4d6195d417124e628612e61a1dcadfc99e50c429625161c45e9099f9615a01` and `b6eb864fc93b79c9fc9ab1054a16b0cc4aec5782a0bbf614cd9c3b909d5bfa69`.

The benchmark runner still exposes and tests the explicit `apply` mode. We retained this reproducibility path and the CLI default. This accession was already used for performance work and is outside the formal holdout.

## Three-run 100k resource A/B

The final release binary was run three times per mode with the balanced
profile and four threads. Medians are:

| Metric | Sidecars off | Apply mode | Delta |
| --- | ---: | ---: | ---: |
| Wall time | 44.16 s | 46.10 s | +4.4% |
| MinTx total | 44.107 s | 46.047 s | +4.4% |
| Maximum RSS | 575,090,688 B | 627,818,496 B | +9.2% |
| Persistent store | 0 | 100,189,689 B | +100,189,689 B |
| Store build | 0 | 1.443 s | +1.443 s |
| Active audit | 0 | 0.628 s | +0.628 s |
| Patch application | 0 | <1 ms | <1 ms |

All three primary FASTAs, active-region TSVs, and every store data file were
byte-identical across repetitions.

## Benchmark integration

`bench/run_real_rnaseq_assemblers.py` now accepts:

```text
--v2-local-refinement-mode off
--v2-local-refinement-mode audit
--v2-local-refinement-mode apply
```

The runner derives isolated store and TSV destinations inside the monitored
tool directory. Existing resource collection therefore measures wall time,
maximum RSS, and peak work-disk usage for the complete feature. Retained
assembly and report artifacts continue through the standard real-RNA accuracy
evaluation.

## Decision

Keep the read store and application machinery experimental. Reject
final-primary-graph one-sided terminals as the next accuracy target: greater
coverage and error-tolerant mate placement still do not produce one
noncompeting, independently supported patch.

The next refinement experiment must move upstream and become two-sided:

1. snapshot a bounded weak interval before destructive graph pruning;
2. require unique primary left and right flanks;
3. query only pages linked to both flanks;
4. build local smaller-k and larger-k alternatives;
5. require exact agreement at both flanks and proper-pair support; and
6. leave competing or over-budget intervals unresolved.

SOTA has not been demonstrated. This cycle makes the next hypothesis
end-to-end benchmarkable and rejects one insufficient refinement target before
it can change production output.

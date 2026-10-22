# Evidence for the ten-proposal performance investigation

This directory is a frozen **pre-integration investigation snapshot**, including `environment.json` and `final-qa.json`. “Unapplied” and `product_source_unchanged` describe that initial phase, not the current product. See [the subsequent integration report](../../performance_adoption_2026-10-22.md) for adopted refinements and new measurements.

See [the evaluation](../../performance_ten_proposals_2026-10-22.md) for decisions and limitations. Each numbered directory contains the independently produced report, unapplied patch, microbenchmark sources/scripts, and per-run evidence. `ab100k/raw.json` includes warmups as well as the measured runs; use `warmup=false` for the three measured pairs.

The experiment compares source commit `cdae89a3aa56bc2cda92ac84e33de74808d9d3a1` using Rust 1.99.1, the locked dependencies, release thin LTO, and eight threads. Inputs are public DRR016127 reads, whose SHA-256 values are recorded. No reads, assembly FASTAs, executables, or Cargo target directories are bundled here. Full local run artifacts remain under `work/performance-ten-20261022/`.

Recalculate summaries without running workloads:

```sh
python3 docs/evidence/performance-ten-2026-10-22/aggregate_results.py
```

The original host's setup and A/B harness are retained as `run_locked.py` and `ab_benchmark.py`. They deliberately record the original absolute lab/data paths and macOS `/usr/bin/time -l` semantics. For another host, first adapt those explicit roots and resource measurement; do not silently mix platforms or toolchains in a before/after claim. Individual reports provide the build and probe commands.

To recreate a candidate, extract the recorded commit to a new directory using `git archive`, copy it to a separate candidate directory, apply that candidate's patch, and build both with `cargo build --locked --release -p mintx-v2 --bin mintx-v2`. The patches are review artifacts and have not been applied to the product checkout. Do not combine their percentages: a joint implementation has not been measured.

`all-proposals.json` distinguishes the ratio of two medians from the median of paired ratios. `temporary_bytes` in the assembly report accounts for raw observation files, not measured peak work-disk occupancy. The index probe's logical allocation peak is not whole-process RSS. Small global changes on this shared host are inconclusive.

The 1M follow-up for proposal 07 has one measured pair, preceded by one warmup per variant; it is a scale-up pilot, not a speedup estimate. Proposal 08 uses three measured pairs after warmups. See the final report for their results. Source reports from agents describe their own 100k scope; parent follow-ups are stored separately as `ab1m-parent/`.

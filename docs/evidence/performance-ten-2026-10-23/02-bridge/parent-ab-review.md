# Parent 100k follow-up

All eight runs have identical FASTA/confidence/tier hashes and all 177 non-timing report values. CPU medians 38.40 -> 37.37 s (2.68% lower); wall medians 21.001 -> 18.439 s. Paired wall changes -2.28%, +12.72%, +11.96% show external variability. Do not advertise the 12.20% median wall ratio as a universal speedup. Keep for integrated validation, pending the queued per-batch CPU probe.

Child command session IDs are not readable through the parent exec tool (63264 returned Unknown process id). The queued commands are not restarted; CPU output is collected from their durable files, and final main-worktree checks independently exercise the permanent hop-boundary test.

## Completed parent CPU follow-up

The child processes were no longer running after its final answer, so the parent reran run_cpu.py once under its own shared lock (parent-cpu-followup.log, exit 0). Both path and bounded probes revalidated 376,064 cases. The bounded probe reduces CPU by 45.9–72.5% on depth4/8/16 fixtures. Depth32 fixtures use a higher hop budget and exercise the retained HashSet branch; exact per-case controls are in hybrid-cpu-summary.json. These are fixture DFS CPU costs, not whole assembly percentages.

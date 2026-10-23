# Initial nested-Option implementation (superseded)

Uses delayed lookup at the first edge of each valid-window run, caching hits and misses in `Option<Option<usize>>`. All 140 affected tests and release build passed. Exact mask digests and index bytes matched across all six micro workloads.

Process-CPU median reductions: dense k31 1.4%; sparse k31 11.2%; empty k31 17.8%; N-rich k31 -5.8%; dense k63 14.4%; singleton windows -1.8%. Wall times were very noisy; see raw samples. Dense k31 paired CPU reductions ranged from -29.8% to +32.8% (paired median +3.2%). This was insufficient to recommend adoption.

The one permitted refinement removes the nested state check, retaining the same exact lookup counts. See the parent report for the final decision.

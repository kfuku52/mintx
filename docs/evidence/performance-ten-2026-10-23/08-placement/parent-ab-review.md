# Parent adoption decision: do not integrate proposal 08

All eight runs have identical output hashes and all 177 non-timing report values. The three measured wall pairs regress by 3.59%, 3.74%, and 3.04%. CPU median rises 34.50 -> 34.86 s (1.04%). Process RSS median changes by less than 1% and is noisy. Local allocation/long-read heap reductions are real, but default real-RNA throughput has no demonstrated benefit and all wall pairs are slower. Retain the patch as a future long-read-specific experiment, without applying it to main. No further runs are needed for this adoption decision.

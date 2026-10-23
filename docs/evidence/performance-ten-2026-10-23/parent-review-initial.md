# Initial parent source review

Baseline beee8d9 has 799 passing Rust tests across 10 test targets. Review below precedes measurement and is not an adoption decision.

- Proposal 01: the three scores remain independent integer sums; every valid window and alternative is visited once in either loop order. Canonical minimum, shift positions, gain/threshold saturation and final tie ordering are preserved. No change to which bases are corrected simultaneously. Additional boundary/randomized tests still needed as prepared by the owner.
- Proposal 03: read_line private return type changes from Option<String> to bool; only header ownership remains. Removing trailing CR/LF by truncating the private buffer produces the same borrowed slice formerly copied by to_string. Sequence trim, untrimmed quality contents, pending headers, line_no and error strings appear preserved. Full Reader output/error comparison remains required.

Final review must inspect the frozen patches actually benchmarked, not only these in-progress copies.

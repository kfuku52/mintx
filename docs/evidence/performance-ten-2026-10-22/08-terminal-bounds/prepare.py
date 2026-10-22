from pathlib import Path
import difflib
lab=Path('/tmp/mintx-perf-20261022');out=Path('/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/08-terminal-bounds')
p=lab/'candidate-08/crates/mintx-v2/src/lib.rs';baseline=(lab/'baseline/crates/mintx-v2/src/lib.rs').read_text();s=baseline
start=s.index('fn mate_maps_near_terminal(');end=s.index('\nfn collect_terminal_observations(',start);old=s[start:end]
block='''        let near_terminal = transcript.windows(k).enumerate().any(|(position, window)| {
            if window != marker {
                return false;
            }
            match side {
                EndSide::Prefix => position <= max_fragment_bases,
                EndSide::Suffix => {
                    position
                        .saturating_add(k)
                        .saturating_add(max_fragment_bases)
                        >= transcript.len()
                }
            }
        });'''
new=old.replace('    let mut matched = 0_usize;','''    // Only k-mer starts in the allowed terminal interval can supply a mate hit.
    let terminal = match side {
        EndSide::Prefix => &transcript[..transcript.len().min(max_fragment_bases.saturating_add(k))],
        EndSide::Suffix => &transcript[transcript.len().saturating_sub(k).saturating_sub(max_fragment_bases)..],
    };
    let mut matched = 0_usize;''').replace(block,'        let near_terminal = terminal.windows(k).any(|window| window == marker);')
assert new!=old and block not in new
s=s[:start]+new+s[end:]
reference=old.replace('fn mate_maps_near_terminal(','fn mate_maps_near_terminal_reference(')
tests='''
    #[test]
    fn bounded_terminal_mate_lookup_matches_frozen_full_scan() {
        let mut state = 71839_u64;
        for len in [0, 1, 3, 8, 27, 101, 701, 2048] {
            let mut transcript = (0..len).map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 32) as usize & 3]
            }).collect::<Vec<_>>();
            // A repeating string exercises many distinct allowed and disallowed matches.
            for repetitive in [false, true] {
                if repetitive { transcript.fill(b'A'); }
                for k in [1, 3, 7, 27, 63] {
                    let mut mates = vec![Vec::new(), vec![b'N'; 101], vec![b'A'; 101]];
                    if len >= k {
                        for pos in [0, 1.min(len-k), (len-k)/2, len-k] {
                            mates.push(transcript[pos..(pos+101).min(len)].to_vec());
                        }
                    }
                    for mate in &mates {
                        for side in [EndSide::Prefix, EndSide::Suffix] {
                            for bound in [0, 1, 3, 26, 27, 100, 700, usize::MAX] {
                                for minimum in [0, 1, 2, 8, 9] {
                                    assert_eq!(
                                        mate_maps_near_terminal(mate, &transcript, side, k, bound, minimum),
                                        mate_maps_near_terminal_reference(mate, &transcript, side, k, bound, minimum),
                                        "len={len} k={k} bound={bound} minimum={minimum} side={side:?} repetitive={repetitive} mate={mate:?}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        // Hits exactly at the inclusive prefix/suffix start boundary and immediately outside it.
        for side in [EndSide::Prefix, EndSide::Suffix] {
            for k in [1, 3, 27] {
                for bound in [0, 1, 26, 700] {
                    let len = 2048_usize;
                    let allowed = match side { EndSide::Prefix => bound, EndSide::Suffix => len-k-bound };
                    let outside = match side { EndSide::Prefix => allowed+1, EndSide::Suffix => allowed.saturating_sub(1) };
                    for position in [allowed, outside] {
                        let mut transcript = vec![b'A'; len];
                        transcript[position..position+k].fill(b'C');
                        let mate = vec![b'C'; k];
                        assert_eq!(mate_maps_near_terminal(&mate, &transcript, side, k, bound, 1), mate_maps_near_terminal_reference(&mate, &transcript, side, k, bound, 1));
                    }
                }
            }
        }
    }
'''
s=s.rstrip();assert s.endswith('}');s=s[:-1]+ '\n'+reference+tests+'}\n';p.write_text(s)
(out/'original-function.rs').write_text(old)
(out/'candidate-function.rs').write_text(new)
(out/'candidate.patch').write_text(''.join(difflib.unified_diff(baseline.splitlines(True),s.splitlines(True),fromfile='a/crates/mintx-v2/src/lib.rs',tofile='b/crates/mintx-v2/src/lib.rs')))

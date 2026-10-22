#[inline(never)]
fn baseline(
    mate: &[u8],
    transcript: &[u8],
    side: EndSide,
    k: usize,
    max_fragment_bases: usize,
    min_matches: usize,
) -> bool {
    if mate.len() < k || transcript.len() < k {
        return false;
    }
    let window_count = mate.len() - k + 1;
    let samples = window_count.min(8);
    let mut offsets = (0..samples)
        .map(|index| {
            if samples == 1 {
                0
            } else {
                index * (window_count - 1) / (samples - 1)
            }
        })
        .collect::<Vec<_>>();
    offsets.dedup();
    let mut matched = 0_usize;
    for offset in offsets {
        let marker = &mate[offset..offset + k];
        let near_terminal = transcript.windows(k).enumerate().any(|(position, window)| {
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
        });
        if near_terminal {
            matched += 1;
            if matched >= min_matches {
                return true;
            }
        }
    }
    false
}

#[inline(never)]
fn candidate(
    mate: &[u8],
    transcript: &[u8],
    side: EndSide,
    k: usize,
    max_fragment_bases: usize,
    min_matches: usize,
) -> bool {
    if mate.len() < k || transcript.len() < k {
        return false;
    }
    let window_count = mate.len() - k + 1;
    let samples = window_count.min(8);
    let mut offsets = (0..samples)
        .map(|index| {
            if samples == 1 {
                0
            } else {
                index * (window_count - 1) / (samples - 1)
            }
        })
        .collect::<Vec<_>>();
    offsets.dedup();
    // Only k-mer starts in the allowed terminal interval can supply a mate hit.
    let terminal = match side {
        EndSide::Prefix => {
            &transcript[..transcript.len().min(max_fragment_bases.saturating_add(k))]
        }
        EndSide::Suffix => {
            &transcript[transcript
                .len()
                .saturating_sub(k)
                .saturating_sub(max_fragment_bases)..]
        }
    };
    let mut matched = 0_usize;
    for offset in offsets {
        let marker = &mate[offset..offset + k];
        let near_terminal = terminal.windows(k).any(|window| window == marker);
        if near_terminal {
            matched += 1;
            if matched >= min_matches {
                return true;
            }
        }
    }
    false
}

use std::hint::black_box;
use std::time::Instant;
#[derive(Debug, Clone, Copy)] enum EndSide { Prefix, Suffix }
fn dna(len:usize)->Vec<u8>{ let mut state=987123_u64; (0..len).map(|_|{state=state.wrapping_mul(6364136223846793005).wrapping_add(1);b"ACGT"[(state>>32)as usize&3]}).collect() }
fn main(){
 println!("len,side,case,rep,variant,ns,iters,hits");
 for len in [512,4096,65536] {
  let transcript=dna(len);
  let iters=(1_000_000/len).max(16);
  for side in [EndSide::Prefix,EndSide::Suffix] {
   let name=match side{EndSide::Prefix=>"prefix",EndSide::Suffix=>"suffix"};
   for present in [false,true]{
    let mate=if !present{vec![b'N';101]}else{match side{EndSide::Prefix=>transcript[..101].to_vec(),EndSide::Suffix=>transcript[len-101..].to_vec()}};
    let expected=baseline(&mate,&transcript,side,27,700,2);assert_eq!(expected,candidate(&mate,&transcript,side,27,700,2));
    for rep in 0..8 {
     for variant in if rep%2==0{[0,1]}else{[1,0]} {
      let f:fn(&[u8],&[u8],EndSide,usize,usize,usize)->bool=if variant==0{baseline}else{candidate};
      let started=Instant::now();let mut hits=0;
      for _ in 0..iters { hits+=usize::from(f(black_box(&mate),black_box(&transcript),black_box(side),black_box(27),black_box(700),black_box(2))); }
      let elapsed=started.elapsed().as_nanos();assert_eq!(hits,usize::from(expected)*iters);
      println!("{len},{name},{},{rep},{variant},{elapsed},{iters},{hits}",if present{"hit"}else{"miss"});
     }
    }
   }
  }
 }
}

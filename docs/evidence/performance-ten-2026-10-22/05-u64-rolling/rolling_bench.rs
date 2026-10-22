use std::hint::black_box;
use std::time::Instant;
const MAX_K: usize = 63;
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Canonical { pub bits: u128, pub forward: bool }
fn bit_mask(k: usize) -> u128 { (1_u128 << (2*k))-1 }
fn encode_base(base: u8) -> Option<u8> { match base { b'A'|b'a'=>Some(0), b'C'|b'c'=>Some(1), b'G'|b'g'=>Some(2), b'T'|b't'|b'U'|b'u'=>Some(3), _=>None } }
pub fn baseline<F>(seq: &[u8], k: usize, mut visit: F)
where
    F: FnMut(usize, Canonical),
{
    if seq.len() < k || k > MAX_K {
        return;
    }
    let mask = bit_mask(k);
    let mut forward = 0_u128;
    let mut reverse = 0_u128;
    let mut valid = 0_usize;
    for (index, &base) in seq.iter().enumerate() {
        let Some(base) = encode_base(base) else {
            forward = 0;
            reverse = 0;
            valid = 0;
            continue;
        };
        forward = ((forward << 2) | base as u128) & mask;
        reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
        valid += 1;
        if valid >= k {
            visit(
                index + 1 - k,
                if forward <= reverse {
                    Canonical {
                        bits: forward,
                        forward: true,
                    }
                } else {
                    Canonical {
                        bits: reverse,
                        forward: false,
                    }
                },
            );
        }
    }
}
pub fn candidate<F>(seq: &[u8], k: usize, mut visit: F)
where
    F: FnMut(usize, Canonical),
{
    if seq.len() < k || k > MAX_K {
        return;
    }
    // Short exact keys fit in one machine word; keep the public u128 key API.
    if (1..=32).contains(&k) {
        let mask = if k == 32 { u64::MAX } else { (1_u64 << (2 * k)) - 1 };
        let mut forward = 0_u64;
        let mut reverse = 0_u64;
        let mut valid = 0_usize;
        for (index, &base) in seq.iter().enumerate() {
            let Some(base) = encode_base(base) else {
                forward = 0;
                reverse = 0;
                valid = 0;
                continue;
            };
            forward = ((forward << 2) | base as u64) & mask;
            reverse = (reverse >> 2) | (((base ^ 3) as u64) << (2 * (k - 1)));
            valid += 1;
            if valid >= k {
                visit(index + 1 - k, Canonical {
                    bits: forward.min(reverse) as u128,
                    forward: forward <= reverse,
                });
            }
        }
        return;
    }
    let mask = bit_mask(k);
    let mut forward = 0_u128;
    let mut reverse = 0_u128;
    let mut valid = 0_usize;
    for (index, &base) in seq.iter().enumerate() {
        let Some(base) = encode_base(base) else {
            forward = 0;
            reverse = 0;
            valid = 0;
            continue;
        };
        forward = ((forward << 2) | base as u128) & mask;
        reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
        valid += 1;
        if valid >= k {
            visit(
                index + 1 - k,
                if forward <= reverse {
                    Canonical {
                        bits: forward,
                        forward: true,
                    }
                } else {
                    Canonical {
                        bits: reverse,
                        forward: false,
                    }
                },
            );
        }
    }
}

fn main() {
 let args: Vec<_> = std::env::args().collect(); let mode=&args[1]; let k=args[2].parse::<usize>().unwrap(); let mixed=args[3]=="mixed";
 let mut seed=0x83c51a7d298bf601u64;
 let reads=(0..4096).map(|_| (0..101).map(|_| {seed^=seed<<13;seed^=seed>>7;seed^=seed<<17; if mixed && seed%47==0 { b'N' } else { b"ACGT"[seed as usize & 3] }}).collect::<Vec<_>>()).collect::<Vec<_>>();
 let mut checksum=0u128; let mut n=0u64; let started=Instant::now();
 for _ in 0..80 { for seq in &reads {
  let mut visit=|offset:usize,c:Canonical| {checksum=checksum.wrapping_add(c.bits ^ offset as u128 ^ c.forward as u128);n+=1;};
  if mode=="baseline" { baseline(black_box(seq),black_box(k),&mut visit) } else { candidate(black_box(seq),black_box(k),&mut visit) }
 }}
 println!("{{\"seconds\":{},\"checksum\":\"{}\",\"windows\":{}}}",started.elapsed().as_secs_f64(),black_box(checksum),black_box(n));
}

from pathlib import Path
import re, shutil
lab=Path('/tmp/mintx-perf-20261022');out=Path('/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/05-u64-rolling')
p=lab/'candidate-05/crates/mintx-kmer/src/lib.rs';s=(lab/'baseline/crates/mintx-kmer/src/lib.rs').read_text()
start=s.index('pub fn for_each_canonical_kmer<F>');end=s.index('\nfn bucket_index',start)
old=s[start:end];(out/'baseline-function.rs').write_text(old)
needle='    let mask = bit_mask(k);'
fast='''    // Short exact keys fit in one machine word; keep the public u128 key API.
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
'''
new=old.replace(needle,fast+needle,1);s=s[:start]+new+s[end:]
test='''    #[test]
    fn narrow_rolling_matches_window_reference_all_valid_widths() {
        let mut cases = vec![Vec::new(), b"A".to_vec(), b"ACGT".repeat(48), b"acgTuUNN!ACGT".repeat(20), b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA".to_vec()];
        let alphabet = b"ACGTacgtUuNn!";
        let mut seed = 0x83c5_1a7d_298b_f601_u64;
        for len in [1, 2, 26, 27, 31, 32, 33, 62, 63, 64, 101, 151, 256] {
            let mut seq = Vec::new();
            for _ in 0..len {
                seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
                seq.push(alphabet[seed as usize % alphabet.len()]);
            }
            cases.push(seq);
        }
        for seq in cases {
            for k in 1..=MAX_K {
                let mut actual = Vec::new();
                for_each_canonical_kmer(&seq, k, |offset, canonical| actual.push((offset, canonical)));
                let expected = seq.windows(k).enumerate().filter_map(|(offset, window)| {
                    encode_kmer(window).map(|bits| (offset, canonical_bits(bits, k)))
                }).collect::<Vec<_>>();
                assert_eq!(actual, expected, "k={k} sequence={seq:?}");
            }
        }
    }

'''
s=s.replace('    fn exact_set_from_sequences(',test+'    fn exact_set_from_sequences(',1);p.write_text(s)
# Standalone benchmark contains exact pre-change function and proposed function.
preamble='''use std::hint::black_box;
use std::time::Instant;
const MAX_K: usize = 63;
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Canonical { pub bits: u128, pub forward: bool }
fn bit_mask(k: usize) -> u128 { (1_u128 << (2*k))-1 }
fn encode_base(base: u8) -> Option<u8> { match base { b'A'|b'a'=>Some(0), b'C'|b'c'=>Some(1), b'G'|b'g'=>Some(2), b'T'|b't'|b'U'|b'u'=>Some(3), _=>None } }
'''
main='''
fn main() {
 let args: Vec<_> = std::env::args().collect(); let mode=&args[1]; let k=args[2].parse::<usize>().unwrap(); let mixed=args[3]=="mixed";
 let mut seed=0x83c51a7d298bf601u64;
 let reads=(0..4096).map(|_| (0..101).map(|_| {seed^=seed<<13;seed^=seed>>7;seed^=seed<<17; if mixed && seed%47==0 { b'N' } else { b"ACGT"[seed as usize & 3] }}).collect::<Vec<_>>()).collect::<Vec<_>>();
 let mut checksum=0u128; let mut n=0u64; let started=Instant::now();
 for _ in 0..80 { for seq in &reads {
  let mut visit=|offset:usize,c:Canonical| {checksum=checksum.wrapping_add(c.bits ^ offset as u128 ^ c.forward as u128);n+=1;};
  if mode=="baseline" { baseline(black_box(seq),black_box(k),&mut visit) } else { candidate(black_box(seq),black_box(k),&mut visit) }
 }}
 println!("{{\\\"seconds\\\":{},\\\"checksum\\\":\\\"{}\\\",\\\"windows\\\":{}}}",started.elapsed().as_secs_f64(),black_box(checksum),black_box(n));
}
'''
(out/'rolling_bench.rs').write_text(preamble+old.replace('for_each_canonical_kmer','baseline',1)+new.replace('for_each_canonical_kmer','candidate',1)+main)
for name in ['ab_benchmark.py','run_locked.py']: shutil.copy2(lab/name,out/name)
print('Prototype and differential test written.')

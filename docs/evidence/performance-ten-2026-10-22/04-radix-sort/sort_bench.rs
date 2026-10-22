use std::{env,fs,hint::black_box,time::Instant};
fn radix_sort_u64(values: &mut [u64]) {
    if values.len() < 2 { return; }
    let mut scratch = vec![0_u64; values.len()];
    let mut source = values;
    let mut target = scratch.as_mut_slice();
    for shift in (0..64).step_by(8) {
        let mut offsets = [0_usize; 256];
        for &value in source.iter() { offsets[((value >> shift) & 255) as usize] += 1; }
        let mut prefix = 0;
        for offset in &mut offsets { let count = *offset; *offset = prefix; prefix += count; }
        for &value in source.iter() {
            let digit = ((value >> shift) & 255) as usize;
            target[offsets[digit]] = value;
            offsets[digit] += 1;
        }
        std::mem::swap(&mut source, &mut target);
    }
}
fn next(state:&mut u64)->u64 { *state^=*state<<13;*state^=*state>>7;*state^=*state<<17;*state }
fn main(){
 let args:Vec<_>=env::args().collect();let mode=&args[1];let kind=&args[2];let n:usize=if kind=="file"{0}else{args[3].parse().unwrap()};
 let mut state=20261022_u64;let mut values=if kind=="file" {fs::read(&args[3]).unwrap().chunks_exact(8).map(|x|u64::from_le_bytes(x.try_into().unwrap())).collect::<Vec<_>>()} else {(0..n).map(|i|{let x=next(&mut state); let bits=match kind.as_str(){"duplicate"=>if i%5!=0{x%4096}else{x&((1<<54)-1)},_=>x&((1<<54)-1)}; (bits<<8)|(x%61)}).collect::<Vec<_>>()};
 if kind=="sorted"{values.sort_unstable();}if kind=="reverse"{values.sort_unstable();values.reverse();}
 let expected={let mut v=values.clone();v.sort_unstable();v};
 let start=Instant::now();if mode=="radix"{radix_sort_u64(black_box(&mut values));}else{black_box(&mut values).sort_unstable();}let ns=start.elapsed().as_nanos();assert_eq!(values,expected);
 let checksum=values.iter().fold(0_u64,|a,&v|a.rotate_left(7)^v);black_box(checksum);
 println!("{{\"mode\":\"{}\",\"kind\":\"{}\",\"n\":{},\"sort_ns\":{},\"checksum\":{}}}",mode,kind,values.len(),ns,checksum);
}

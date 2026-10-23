use std::collections::{HashMap,BTreeMap};
use std::io::BufRead;
use mintx_cdbg::{BidirectedGraph,GraphOptions,UnitigGraph,OrientedUnitig};
use mintx_evidence::{PlacementIndex,EvidenceHypergraph};
use mintx_kmer::{Spectrum,KmerCount,for_each_canonical_kmer};
fn main(){
 let reads:Vec<_>=std::io::BufReader::new(std::fs::File::open(std::env::args().nth(1).unwrap()).unwrap()).split(b'\n').map(|s|s.unwrap()).filter(|s|!s.is_empty()).collect();
 let k=27;let mut counts=HashMap::<u128,u32>::new();
 for seq in &reads {for_each_canonical_kmer(seq,k,|_,c|*counts.entry(c.bits).or_default()+=1);}
 let mut entries:Vec<_>=counts.into_iter().map(|(bits,count)|KmerCount{bits,count,quality_sum:u64::from(count)*40,anchor_count:0}).collect();entries.sort_unstable_by_key(|x|x.bits);
 let graph=BidirectedGraph::from_spectrum(&Spectrum{entries,..Spectrum::default()},k,GraphOptions::default()).unwrap();
 let graph=UnitigGraph::build(&graph).unwrap();let index=PlacementIndex::build(&graph,k);
 let mut histogram=BTreeMap::new();let mut old_classes=HashMap::<Vec<OrientedUnitig>,(usize,usize)>::new();let mut actual=EvidenceHypergraph::default();
 let mut reversed=0;let mut path_length=0;let mut path_capacity=0;
 for seq in &reads {
  let path=index.thread(seq,&graph);*histogram.entry((path.len(),path.capacity())).or_insert(0usize)+=1;
  path_length+=path.len();path_capacity+=path.capacity();
  if !path.is_empty(){
   let reverse=path.iter().rev().map(|u|u.reverse()).collect::<Vec<_>>();
   let (key,cap)=if reverse<path {reversed+=1;(reverse,path.len())} else {(path.clone(),path.capacity())};
   old_classes.entry(key).or_insert((cap,path.capacity()));
  }
  actual.add_read(path);
 }
 let old_elements:usize=old_classes.values().map(|v|v.0).sum();let inplace_elements:usize=old_classes.values().map(|v|v.1).sum();let actual_elements:usize=actual.classes.iter().map(|c|c.path.capacity()).sum();
 assert_eq!(old_classes.len(),actual.classes.len());for c in &actual.classes {assert!(old_classes.contains_key(&c.path));}
 println!("{{\"reads\":{},\"graph_unitigs\":{},\"classes\":{},\"reversed_paths\":{reversed},\"total_length_elements\":{path_length},\"total_input_capacity_elements\":{path_capacity},\"baseline_class_capacity_bytes\":{},\"in_place_class_capacity_bytes\":{},\"candidate_class_capacity_bytes\":{},\"histogram\":[",reads.len(),graph.store.len(),actual.classes.len(),old_elements*std::mem::size_of::<OrientedUnitig>(),inplace_elements*std::mem::size_of::<OrientedUnitig>(),actual_elements*std::mem::size_of::<OrientedUnitig>());
 for (i,((len,capacity),count)) in histogram.iter().enumerate(){println!("{}{{\"len\":{len},\"capacity\":{capacity},\"reads\":{count}}}",if i==0 {""}else{","});}
 println!("]}}");
}

use anyhow::{bail, Result};
use mintx_cdbg::{BidirectedGraph, Node};
use mintx_kmer::for_each_canonical_kmer;

pub struct FrozenObservedEdgeIndex<'a> {
    k: usize,
    nodes: &'a [Node],
    slots: Vec<u32>,
    mask: usize,
    edges: Vec<[u8; 2]>,
}

impl<'a> FrozenObservedEdgeIndex<'a> {
    pub fn new(graph: &'a BidirectedGraph) -> Result<Self> {
        if graph.nodes.len() >= u32::MAX as usize {
            bail!("observed-edge index supports fewer than 2^32 graph nodes");
        }
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < graph.nodes.len() {
            capacity = capacity
                .checked_mul(2)
                .ok_or_else(|| anyhow::anyhow!("observed-edge index is too large"))?;
        }
        let mut slots = vec![0_u32; capacity];
        let mask = capacity - 1;
        for (index, node) in graph.nodes.iter().enumerate() {
            let mut slot = hash_node_bits(node.bits) & mask;
            while slots[slot] != 0 {
                slot = (slot + 1) & mask;
            }
            slots[slot] = u32::try_from(index + 1).unwrap();
        }
        Ok(Self {
            k: graph.k,
            nodes: &graph.nodes,
            slots,
            mask,
            edges: vec![[0; 2]; graph.nodes.len()],
        })
    }

    pub fn ingest(&mut self, sequence: &[u8]) {
        let mut previous: Option<(usize, mintx_kmer::Canonical)> = None;
        for_each_canonical_kmer(sequence, self.k, |offset, current| {
            if let Some((previous_offset, previous_kmer)) = previous {
                if offset == previous_offset + 1 {
                    let source = self.lookup(previous_kmer.bits);
                    let target = self.lookup(current.bits);
                    if let (Some(source), Some(target)) = (source, target) {
                        let appended = mintx_kmer::encode_base(sequence[offset + self.k - 1]);
                        let first = mintx_kmer::encode_base(sequence[previous_offset]);
                        if let (Some(appended), Some(first)) = (appended, first) {
                            let source_orientation = usize::from(!previous_kmer.forward);
                            self.edges[source][source_orientation] |= 1 << appended;
                            let reverse_target_orientation = usize::from(current.forward);
                            self.edges[target][reverse_target_orientation] |= 1 << (first ^ 3);
                        }
                    }
                }
            }
            previous = Some((offset, current));
        });
    }

    pub fn memory_bytes(&self) -> usize {
        self.slots.capacity() * std::mem::size_of::<u32>()
            + self.edges.capacity() * std::mem::size_of::<[u8; 2]>()
    }

    pub fn into_masks(self) -> Vec<[u8; 2]> {
        self.edges
    }

    fn lookup(&self, bits: u128) -> Option<usize> {
        let mut slot = hash_node_bits(bits) & self.mask;
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return None;
            }
            let index = encoded as usize - 1;
            if self.nodes[index].bits == bits {
                return Some(index);
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

fn hash_node_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

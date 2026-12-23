//! One phase over many partitions. Each is phased on its own, and the reads it shares with the one
//! before tell which of its haplotypes is which (DeepVariant's `merge_phased_reads` and
//! `StitchPhaseSets`).

use std::cmp::Ordering;

use crate::calls::Call;
use crate::reads::PartitionReads;

/// Reads that must agree, over those that do not, for two partitions to be phased together.
const MIN_AGREEING: u32 = 2;

/// The haplotypes of a partition's reads.
#[derive(Clone, Debug, Default)]
pub struct ReadPhases {
    /// The keys of the reads that have one, ascending, with the haplotype.
    reads: Vec<(u64, u8)>,
}

impl ReadPhases {
    /// Keeps which of `reads` have which haplotype in `phases` (1 or 2, or 0 for none).
    #[must_use]
    pub fn new(reads: &PartitionReads<'_>, phases: &[u8]) -> Self {
        let phased = phases.iter().enumerate().filter(|&(_, &phase)| phase > 0);
        phased.map(|(i, &phase)| (reads.get(i).key, phase)).collect()
    }
}

impl FromIterator<(u64, u8)> for ReadPhases {
    fn from_iter<T: IntoIterator<Item = (u64, u8)>>(reads: T) -> Self {
        let mut reads: Vec<(u64, u8)> = reads.into_iter().collect();
        reads.sort_unstable();
        reads.dedup_by_key(|&mut (key, _)| key);
        Self { reads }
    }
}

/// How a partition's haplotypes relate to those of the one before it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Join {
    /// The first is the first.
    Same,
    /// The first is the second.
    Swapped,
    /// The reads do not tell.
    Apart,
}

/// The phase set calls are being put in.
#[derive(Clone, Copy, Debug)]
struct PhaseSet {
    /// The partition it began in.
    partition: u32,
    /// How the haplotypes of the last call's partition relate to its.
    join: Join,
    /// The first base of its first call.
    start: u32,
}

/// Goes over the partitions in order and phases their calls together.
#[derive(Debug, Default)]
pub struct Stitcher {
    /// The haplotypes of the last partition with reads, numbered as its phase set numbers them.
    last: Option<ReadPhases>,
    set: Option<PhaseSet>,
}

impl Stitcher {
    /// How the haplotypes of the next partition relate to those of the last.
    pub fn join(&mut self, mut next: ReadPhases) -> Join {
        let (mut same, mut other) = (0_u32, 0_u32);
        if let Some(last) = &self.last {
            let (mut a, mut b) = (last.reads.iter().peekable(), next.reads.iter().peekable());
            while let (Some(&&(key, phase)), Some(&&(next_key, next_phase))) = (a.peek(), b.peek()) {
                match key.cmp(&next_key) {
                    Ordering::Less => _ = a.next(),
                    Ordering::Greater => _ = b.next(),
                    Ordering::Equal => {
                        *if phase == next_phase { &mut same } else { &mut other } += 1;
                        a.next();
                        b.next();
                    }
                }
            }
        }
        let join = match same.cmp(&other) {
            _ if same.abs_diff(other) < MIN_AGREEING => Join::Apart,
            Ordering::Less => Join::Swapped,
            _ => Join::Same,
        };
        if join == Join::Swapped {
            next.reads.iter_mut().for_each(|(_, phase)| *phase = 3 - *phase);
        }
        self.last = Some(next);
        join
    }

    /// Puts the next call in its phase set. It is of partition number `partition`, whose haplotypes
    /// `join` those before it.
    pub fn place(&mut self, call: &mut Call, partition: u32, join: Join) {
        if !call.in_phased_partition {
            return;
        }
        let set = match self.set {
            Some(set) if set.partition == partition => set,
            Some(set) if join != Join::Apart && !call.starts_block => PhaseSet { join, ..set },
            _ => PhaseSet { partition, join, start: call.start },
        };
        self.set = Some(set);
        if call.phased {
            if set.join == Join::Swapped {
                call.genotype.swap(0, 1);
            }
            call.phase_set = Some(set.start + 1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calls::{Filter, Model};

    fn reads(phases: &[(u64, u8)]) -> ReadPhases {
        phases.iter().copied().collect()
    }

    fn call(start: u32, starts_block: bool) -> Call {
        Call {
            start,
            reference: b"A".to_vec(),
            alternates: vec![b"C".to_vec()],
            genotype: [0, 1],
            phased: true,
            phase_set: None,
            genotype_quality: 40,
            quality: 40.0,
            filter: Filter::Pass,
            depth: 20,
            allele_depths: vec![10, 10],
            likelihoods: vec![-4.0, 0.0, -4.0],
            model: Model::Small,
            in_phased_partition: true,
            starts_block,
        }
    }

    #[test]
    fn partitions_join_by_two_more_reads() {
        let mut stitcher = Stitcher::default();
        assert_eq!(stitcher.join(reads(&[(1, 1), (2, 1), (3, 2), (4, 2)])), Join::Apart, "the first has none before");
        assert_eq!(stitcher.join(reads(&[(2, 2), (3, 1), (9, 1), (5, 2)])), Join::Swapped);
        // Swapping the second partition's reads made 9 the second haplotype's and 5 the first's.
        assert_eq!(stitcher.join(reads(&[(9, 2), (5, 1), (6, 1)])), Join::Same);
        assert_eq!(stitcher.join(reads(&[(9, 2), (7, 1)])), Join::Apart, "one read is not enough");
        assert_eq!(stitcher.join(ReadPhases::default()), Join::Apart);
    }

    #[test]
    fn calls_are_named_after_the_first_of_their_set() {
        let mut stitcher = Stitcher::default();
        let mut place = |start, starts_block, partition, join| {
            let mut call = call(start, starts_block);
            stitcher.place(&mut call, partition, join);
            (call.phase_set, call.genotype)
        };
        assert_eq!(place(99, false, 0, Join::Apart), (Some(100), [0, 1]));
        // The partition a set begins in keeps it, whatever its candidates say.
        assert_eq!(place(149, true, 0, Join::Apart), (Some(100), [0, 1]));
        assert_eq!(place(199, false, 1, Join::Swapped), (Some(100), [1, 0]));
        assert_eq!(place(249, true, 1, Join::Swapped), (Some(250), [1, 0]));
        assert_eq!(place(299, false, 2, Join::Same), (Some(250), [0, 1]));
        assert_eq!(place(349, false, 3, Join::Apart), (Some(350), [0, 1]));
    }
}

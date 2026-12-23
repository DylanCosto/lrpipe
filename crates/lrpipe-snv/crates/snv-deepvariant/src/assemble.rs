//! Puts the partitions together again: calls that overlap are made to agree and phased together
//! across partitions, and laid between the blocks of positions without one.

use std::collections::VecDeque;

use crate::calls::Call;
use crate::conflicts;
use crate::gvcf::Block;
use crate::phase_sets::{Join, ReadPhases, Stitcher};
use crate::regions::Interval;

/// What was found in a partition.
#[derive(Clone, Debug, Default)]
pub struct Partition {
    /// The number of its contig.
    pub contig: usize,
    /// The base after its last.
    pub end: u32,
    /// Its calls, in order.
    pub calls: Vec<Call>,
    /// The blocks of its positions, in order: those the calls cover too.
    pub blocks: Vec<Block>,
    /// The haplotypes of its reads, if it has any and they were phased.
    pub reads: Option<ReadPhases>,
}

/// A line of the output.
#[derive(Clone, Copy, Debug)]
pub enum Record<'a> {
    /// A call, for the VCF and the gVCF.
    Call(&'a Call),
    /// A block of positions, for the gVCF alone.
    Block(Block),
}

/// Takes partitions in the genome's order and gives out the records in theirs.
#[derive(Debug, Default)]
pub struct Assembler {
    stitcher: Stitcher,
    /// The partitions so far.
    partitions: u32,
    /// The contig of the last.
    contig: usize,
    /// The calls that a later one may overlap, with their partition and how it joins the others.
    open: Vec<Call>,
    from: Vec<(u32, Join)>,
    /// The end of the open calls.
    open_end: u32,
    /// The end of the calls given out.
    covered: u32,
    /// Blocks that later calls may cover.
    blocks: VecDeque<Block>,
}

impl Assembler {
    /// Adds the next partition and hands the records that nothing after it can change to `give`,
    /// with the number of their contig.
    pub fn push(&mut self, partition: Partition, mut give: impl FnMut(usize, Record<'_>)) {
        if partition.contig != self.contig {
            self.finish(&mut give);
            self.contig = partition.contig;
        }
        let number = self.partitions;
        self.partitions += 1;
        let join = partition.reads.map_or(Join::Same, |reads| self.stitcher.join(reads));
        self.blocks.extend(partition.blocks);
        for call in partition.calls {
            if call.start >= self.open_end {
                self.settle(&mut give);
            }
            self.open_end = self.open_end.max(call.end());
            self.open.push(call);
            self.from.push((number, join));
        }
        if self.open_end <= partition.end {
            self.finish(give);
        }
    }

    /// Hands out the remaining records: nothing more comes that they overlap.
    pub fn finish(&mut self, mut give: impl FnMut(usize, Record<'_>)) {
        self.settle(&mut give);
        self.give_blocks(u32::MAX, &mut give);
        (self.open_end, self.covered) = (0, 0);
    }

    /// Hands out the open calls, which no later one overlaps, and the blocks before them.
    fn settle(&mut self, give: &mut impl FnMut(usize, Record<'_>)) {
        let mut calls = std::mem::take(&mut self.open);
        let mut from = std::mem::take(&mut self.from);
        conflicts::resolve(&mut calls);
        for (mut call, (partition, join)) in calls.drain(..).zip(from.drain(..)) {
            self.stitcher.place(&mut call, partition, join);
            self.give_blocks(call.start, give);
            give(self.contig, Record::Call(&call));
            self.covered = self.covered.max(call.end());
        }
        (self.open, self.from) = (calls, from);
    }

    /// Hands out the blocks before position `until`, without the positions calls cover.
    fn give_blocks(&mut self, until: u32, give: &mut impl FnMut(usize, Record<'_>)) {
        while let Some(block) = self.blocks.front_mut() {
            let Interval { start, end } = block.interval;
            let interval = Interval { start: start.max(self.covered), end: end.min(until) };
            if !interval.is_empty() {
                give(self.contig, Record::Block(Block { interval, ..*block }));
            }
            if end > until {
                block.interval.start = start.max(until);
                break;
            }
            self.blocks.pop_front();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calls::{Filter, Model};
    use crate::gvcf::Confidence;
    use crate::regions::Ploidy;

    fn call(start: u32, len: usize) -> Call {
        Call {
            start,
            reference: vec![b'A'; len],
            alternates: vec![b"C".to_vec()],
            genotype: [0, 1],
            phased: false,
            phase_set: None,
            genotype_quality: 40,
            quality: 40.0,
            filter: Filter::Pass,
            depth: 20,
            allele_depths: vec![10, 10],
            likelihoods: vec![-4.0, 0.0, -4.0],
            model: Model::Small,
            in_phased_partition: false,
            starts_block: false,
        }
    }

    fn partition(contig: usize, end: u32, calls: &[(u32, usize)], blocks: &[(u32, u32)]) -> Partition {
        let block = |&(start, end): &(u32, u32)| Block {
            interval: Interval { start, end },
            min_depth: 30,
            confidence: Confidence::of(30, 30, Ploidy::Diploid),
        };
        Partition {
            contig,
            end,
            calls: calls.iter().map(|&(start, len)| call(start, len)).collect(),
            blocks: blocks.iter().map(block).collect(),
            reads: None,
        }
    }

    /// The records of `partitions`, as contig, start, end and whether they are calls.
    fn assembled(partitions: Vec<Partition>) -> Vec<(usize, u32, u32, bool)> {
        let mut records = Vec::new();
        let mut give = |contig: usize, record: Record<'_>| {
            records.push(match record {
                Record::Call(call) => (contig, call.start, call.end(), true),
                Record::Block(Block { interval, .. }) => (contig, interval.start, interval.end, false),
            });
        };
        let mut assembler = Assembler::default();
        for partition in partitions {
            assembler.push(partition, &mut give);
        }
        assembler.finish(&mut give);
        records
    }

    #[test]
    fn blocks_make_way_for_calls() {
        let calls = [(10, 1), (20, 5), (22, 1), (40, 2)];
        let blocks = [(0, 15), (15, 21), (21, 24), (24, 40), (41, 50)];
        let expected = [
            (0, 0, 10, false),
            (0, 10, 11, true),
            (0, 11, 15, false),
            (0, 15, 20, false),
            (0, 20, 25, true),
            (0, 22, 23, true),
            (0, 25, 40, false),
            (0, 40, 42, true),
            (0, 42, 50, false),
        ];
        assert_eq!(assembled(vec![partition(0, 50, &calls, &blocks)]), expected);
    }

    #[test]
    fn calls_reach_into_the_next_partition_but_not_the_next_contig() {
        let partitions = vec![
            partition(0, 50, &[(48, 5)], &[(0, 50)]),
            partition(0, 100, &[(51, 1), (60, 1)], &[(50, 100)]),
            partition(0, 200, &[(199, 9)], &[(150, 200)]),
            partition(1, 50, &[(5, 1)], &[(0, 50)]),
        ];
        let expected = [
            (0, 0, 48, false),
            (0, 48, 53, true),
            (0, 51, 52, true),
            (0, 53, 60, false),
            (0, 60, 61, true),
            (0, 61, 100, false),
            (0, 150, 199, false),
            (0, 199, 208, true),
            (1, 0, 5, false),
            (1, 5, 6, true),
            (1, 6, 50, false),
        ];
        assert_eq!(assembled(partitions), expected);
    }
}

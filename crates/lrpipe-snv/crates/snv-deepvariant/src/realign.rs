//! Aligns reads to a haplotype, as DeepVariant does before it draws them against a candidate's
//! alternate allele: `FastPassAligner` with one haplotype, which is also its reference.

use rayon::prelude::*;
use snv_ssw::{Aligner, LocalAlignment};

use crate::reads::{CigarOp, OpKind};

/// Bases a read and the haplotype must share in a row for a gapless alignment.
const SEED: usize = 32;

/// Mismatches a gapless alignment may have.
const MAX_MISMATCHES: u32 = 2;

/// Pairs of a read's and the haplotype's bases from which on aligning them is shared among threads,
/// some hundredths of a second's work. Beside a deletion of 17,000 bases in a crowded repeat, one
/// candidate's reads have taken one thread minutes.
const MUCH: usize = 1 << 26;

/// The reads a thread then takes at a time: twice what the aligner does at once.
const TOGETHER: usize = 8;

/// A haplotype reads are aligned to.
#[derive(Debug)]
pub struct Haplotype {
    bases: Vec<u8>,
    aligner: Aligner,
}

/// Where a read lies on a haplotype.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Placement {
    /// It shares nothing with it.
    Nowhere,
    /// Its alignment cannot be used (its gaps are not as far left as they go, or it runs over the
    /// haplotype's end), so it stays where it was on the reference.
    AsBefore,
    /// From this base of the haplotype on.
    At(u32, Vec<CigarOp>),
}

impl Haplotype {
    /// A haplotype of these bases, in upper case.
    #[must_use]
    pub fn new(bases: Vec<u8>) -> Self {
        let aligner = Aligner::new(&bases);
        Self { bases, aligner }
    }

    /// Its bases.
    #[must_use]
    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    /// Aligns each of `reads`, given their bases in upper case; many long ones on the threads of
    /// the pool this is called in, which changes nothing about where they lie.
    #[must_use]
    pub fn place(&self, reads: &[&[u8]]) -> Vec<Placement> {
        let bases: usize = reads.iter().map(|read| read.len()).sum();
        if bases.saturating_mul(self.bases.len()) < MUCH {
            return self.place_here(reads);
        }
        // Reads of like length are aligned together.
        let mut order: Vec<usize> = (0..reads.len()).collect();
        order.sort_by_key(|&i| reads[i].len());
        let place = |some: &[usize]| {
            let those: Vec<&[u8]> = some.iter().map(|&i| reads[i]).collect();
            some.iter().copied().zip(self.place_here(&those)).collect::<Vec<_>>()
        };
        let mut placed: Vec<(usize, Placement)> = order.par_chunks(TOGETHER).flat_map_iter(place).collect();
        placed.sort_unstable_by_key(|&(i, _)| i);
        placed.into_iter().map(|(_, placement)| placement).collect()
    }

    /// [`Self::place`] on this thread.
    fn place_here(&self, reads: &[&[u8]]) -> Vec<Placement> {
        let gapless: Vec<Option<usize>> = reads.iter().map(|read| self.place_gapless(read)).collect();
        let others: Vec<&[u8]> =
            reads.iter().zip(&gapless).filter(|(_, at)| at.is_none()).map(|(read, _)| *read).collect();
        let mut alignments = self.aligner.align_each_1_2_5(&others).into_iter();
        let placed = reads.iter().zip(gapless).map(|(read, at)| match at {
            Some(start) => Placement::At(start as u32, vec![CigarOp { kind: OpKind::Match, len: read.len() as u32 }]),
            None => match alignments.next().expect("one for each read") {
                Some(alignment) => self.place_as(&alignment, read),
                None => Placement::Nowhere,
            },
        });
        placed.collect()
    }

    /// Where an alignment puts a read.
    fn place_as(&self, alignment: &LocalAlignment, read: &[u8]) -> Placement {
        let left = self.bases.len() as u32 - alignment.ref_begin;
        match to_reference(alignment, read.len() as u32, left) {
            Some(ops) if self.is_normalized(&ops, alignment.ref_begin as usize, read) => {
                Placement::At(alignment.ref_begin, ops)
            }
            _ => Placement::AsBefore,
        }
    }

    /// The best start of a gapless alignment: the one with the fewest mismatches and, of those,
    /// the one DeepVariant meets first as it looks up the haplotype's seeds from left to right.
    fn place_gapless(&self, read: &[u8]) -> Option<usize> {
        if read.len() <= SEED || read.len() > self.bases.len() {
            return None;
        }
        let mut starts: Vec<(u32, usize)> = (0..=self.bases.len() - read.len())
            .filter_map(|start| Some((mismatches(&self.bases[start..start + read.len()], read)?, start)))
            .collect();
        starts.sort_unstable();
        starts.chunk_by(|a, b| a.0 == b.0).find_map(|same| {
            if let [(_, start)] = same
                && *start > 0
            {
                return first_seed(&self.bases[*start..], read).map(|_| *start);
            }
            let met = same.iter().filter_map(|&(_, start)| Some((self.first_seed(read, start)?, start)));
            met.min().map(|(_, start)| start)
        })
    }

    /// The first seed that leads to `start`, by its place in the haplotype and then in the read.
    fn first_seed(&self, read: &[u8], start: usize) -> Option<(usize, usize)> {
        let first = first_seed(&self.bases[start..], read).map(|offset| (start + offset, offset));
        if start > 0 || first == Some((0, 0)) {
            return first;
        }
        // A seed further into the read than into the haplotype leads to the haplotype's start.
        let last = first.map_or(self.bases.len() - SEED, |(at, _)| at);
        (0..=last)
            .find_map(|at| {
                let seed = &self.bases[at..at + SEED];
                (at..=read.len() - SEED).find(|&offset| read[offset..offset + SEED] == *seed).map(|offset| (at, offset))
            })
            .or(first)
    }

    /// Whether no gap could move left: the last base of each differs from the one before it
    /// (`IsAlignmentNormalized`).
    fn is_normalized(&self, ops: &[CigarOp], start: usize, read: &[u8]) -> bool {
        let (mut at, mut offset) = (start, 0);
        for op in ops {
            let len = op.len as usize;
            match op.kind {
                OpKind::SoftClip => offset += len,
                OpKind::Deletion => {
                    let Some(deleted) = self.bases.get(at..at + len) else { return false };
                    if offset > 0 && deleted.last() == Some(&read[offset - 1]) {
                        return false;
                    }
                    at += len;
                }
                OpKind::Insertion => {
                    if at > 0 && read[offset + len - 1] == self.bases[at - 1] {
                        return false;
                    }
                    offset += len;
                }
                _ => {
                    at += len;
                    offset += len;
                }
            }
        }
        true
    }
}

/// How many bases differ, `N` equalling any, or `None` if more than are allowed.
fn mismatches(haplotype: &[u8], read: &[u8]) -> Option<u32> {
    let mut found = 0;
    for (haplotype, read) in haplotype.chunks(32).zip(read.chunks(32)) {
        let differ = haplotype.iter().zip(read).map(|(&a, &b)| u8::from((a != b) & (a != b'N') & (b != b'N')));
        found += u32::from(differ.sum::<u8>());
        if found > MAX_MISMATCHES {
            return None;
        }
    }
    Some(found)
}

/// The first place a whole seed is the same in both, side by side.
fn first_seed(haplotype: &[u8], read: &[u8]) -> Option<usize> {
    let mut same = 0;
    haplotype
        .iter()
        .zip(read)
        .position(|(a, b)| {
            same = if a == b { same + 1 } else { 0 };
            same == SEED
        })
        .map(|last| last + 1 - SEED)
}

/// A read's operations as they are put together, never over more bases than it has.
struct Merged {
    ops: Vec<CigarOp>,
    read_len: u32,
    aligned: u32,
}

impl Merged {
    /// Adds an operation (`MergeCigarOp`, base by base).
    fn push(&mut self, kind: OpKind, mut len: u32) {
        while len > 0 && self.aligned < self.read_len {
            let last = self.ops.last().map(|op| op.kind);
            let opposite = matches!(
                (last, kind),
                (Some(OpKind::Deletion), OpKind::Insertion) | (Some(OpKind::Insertion), OpKind::Deletion)
            );
            if opposite {
                // An inserted and a deleted base make a match, put before the rest of the gap.
                let gap = self.ops.pop().expect("the gap was just looked at");
                match self.ops.last_mut() {
                    Some(before) if before.kind == OpKind::Match => before.len += 1,
                    _ => self.ops.push(CigarOp { kind: OpKind::Match, len: 1 }),
                }
                if gap.len > 1 {
                    self.ops.push(CigarOp { len: gap.len - 1, ..gap });
                }
                self.aligned += u32::from(kind == OpKind::Insertion);
                len -= 1;
                continue;
            }
            let added = if kind == OpKind::Deletion { len } else { len.min(self.read_len - self.aligned) };
            match self.ops.last_mut() {
                Some(op) if op.kind == kind => op.len += added,
                _ => self.ops.push(CigarOp { kind, len: added }),
            }
            self.aligned += if kind == OpKind::Deletion { 0 } else { added };
            return;
        }
    }
}

/// The operations of a read aligned to a haplotype that is the reference, of which `left` bases
/// remain from its start (`CalculateReadToRefAlignment`). `None` if some of the read is left over.
fn to_reference(alignment: &LocalAlignment, read_len: u32, mut left: u32) -> Option<Vec<CigarOp>> {
    let mut merged = Merged { ops: Vec::with_capacity(alignment.ops.len() + 2), read_len, aligned: 0 };
    merged.push(OpKind::SoftClip, alignment.query_begin);
    let clipped = read_len - alignment.query_end - 1;
    let aligned = alignment.ops.iter().map(|&(op, len)| match op {
        b'I' => (OpKind::Insertion, len),
        b'D' => (OpKind::Deletion, len),
        _ => (OpKind::Match, len),
    });
    let mut ops = aligned.chain((clipped > 0).then_some((OpKind::SoftClip, clipped)));
    // Once the haplotype is used up, whole operations are added; before that, base by base.
    let mut unfinished = None;
    while merged.aligned < read_len {
        let Some((kind, len)) = ops.next() else { break };
        if left == 0 {
            merged.push(kind, len);
            continue;
        }
        let used = if kind == OpKind::Insertion { len } else { len.min(left) };
        merged.push(kind, used);
        if kind != OpKind::Insertion {
            left -= used;
        }
        if used < len {
            if kind == OpKind::SoftClip {
                merged.push(kind, len - used);
            } else {
                unfinished = Some(kind);
            }
        }
    }
    (unfinished.is_none() && ops.next().is_none()).then_some(merged.ops)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reads::tests::contig;

    #[test]
    fn many_long_reads_lie_where_each_lies_alone() {
        let bases = contig(3000);
        // Pieces of the haplotype, some with a deletion, an insertion or bases of their own.
        let reads: Vec<Vec<u8>> = (0..12)
            .map(|i| {
                let mut read = bases[i * 7..bases.len() - i * 11].to_vec();
                match i % 4 {
                    1 => drop(read.drain(900..900 + 5 * i)),
                    2 => drop(read.splice(1200..1200, bases[..3 * i].to_vec())),
                    3 => read[..200].reverse(),
                    _ => {}
                }
                read
            })
            .chain([b"ACGT".to_vec(), Vec::new()])
            .collect();
        let reads: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
        let haplotype = Haplotype::new(bases);
        assert!(
            reads.iter().map(|read| read.len()).sum::<usize>() * haplotype.bases().len() >= MUCH,
            "enough to share"
        );
        let alone: Vec<Placement> = reads.iter().flat_map(|&read| haplotype.place_here(&[read])).collect();
        assert_eq!(haplotype.place(&reads), alone);
        assert!(alone.iter().any(|place| matches!(place, Placement::At(_, ops) if ops.len() > 1)), "gaps too");
        assert_eq!(alone.last(), Some(&Placement::Nowhere));
    }
}

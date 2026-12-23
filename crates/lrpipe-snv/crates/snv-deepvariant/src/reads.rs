//! The aligned reads of a stretch of a contig, decoded once for every partition they lie in.

use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
use std::io;

use lrpipe_reads::{Decoding, Fields, IndexedReads, MdNm, Tags};
use pasta::bam;

use crate::regions::Interval;
use crate::rng::NumpyRandom;

/// Reads a partition keeps at most (`--max_reads_per_partition`): a sample of a crowded one's.
const MAX_READS: usize = 1500;

/// The seed DeepVariant draws each partition's sample with.
const SAMPLE_SEED: u32 = 609_314_161;

/// The lowest mapping quality a read is used with.
const MIN_MAPPING_QUALITY: u8 = 1;

/// What a CIGAR operation does. `=`, `X` and `M` are one kind: every base is compared with the
/// reference anyway.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpKind {
    /// Aligned bases, matching the reference or not.
    Match,
    /// Bases the reference does not have.
    Insertion,
    /// Reference bases the read does not have.
    Deletion,
    /// A skipped stretch of the reference (`N`).
    Skip,
    /// Unaligned bases at an end of the read.
    SoftClip,
    /// Unaligned bases the record leaves out.
    HardClip,
    /// Padding.
    Pad,
}

/// One operation of an alignment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CigarOp {
    /// What it does.
    pub kind: OpKind,
    /// Over how many bases.
    pub len: u32,
}

impl CigarOp {
    /// The reference bases it covers.
    #[must_use]
    pub fn on_reference(self) -> u32 {
        if matches!(self.kind, OpKind::Match | OpKind::Deletion | OpKind::Skip) { self.len } else { 0 }
    }

    /// The read's bases it covers.
    #[must_use]
    pub fn on_read(self) -> u32 {
        if matches!(self.kind, OpKind::Match | OpKind::Insertion | OpKind::SoftClip) { self.len } else { 0 }
    }
}

/// One alignment's fixed-size fields, and where its bases, operations and name are.
#[derive(Clone, Debug)]
struct Stored {
    start: u32,
    end: u32,
    seq: (usize, u32),
    ops: (usize, u32),
    name: (usize, u32),
    key: u64,
    mapping_quality: u8,
    number: u8,
    reverse: bool,
    supplementary: bool,
}

/// A read's alignment.
#[derive(Clone, Copy, Debug)]
pub struct Read<'a> {
    /// The first reference base it covers.
    pub start: u32,
    /// The reference base after the last it covers.
    pub end: u32,
    /// Its bases, in upper case.
    pub seq: &'a [u8],
    /// Its base qualities, one per base.
    pub qual: &'a [u8],
    /// Its operations, neighbouring matches joined.
    pub ops: &'a [CigarOp],
    /// Its name.
    pub name: &'a [u8],
    /// 1 for the second read of a pair, else 0.
    pub number: u8,
    /// A hash of its name and number, by which it is known in other partitions too.
    pub key: u64,
    /// Its mapping quality.
    pub mapping_quality: u8,
    /// Whether it is on the reverse strand.
    pub reverse: bool,
    /// Whether it is a supplementary alignment.
    pub supplementary: bool,
}

/// The reads DeepVariant uses of those overlapping a stretch of a contig, in the file's order.
#[derive(Clone, Debug, Default)]
pub struct Reads {
    reads: Vec<Stored>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    ops: Vec<CigarOp>,
    names: Vec<u8>,
}

/// The two bases of each packed byte, as htslib spells them.
const BASES: [[u8; 2]; 256] = {
    let letters = b"=ACMGRSVTWYHKDBN";
    let mut table = [[0; 2]; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = [letters[i >> 4], letters[i & 15]];
        i += 1;
    }
    table
};

impl Reads {
    /// Makes `source` decode only what is read here.
    pub fn prepare(source: &mut IndexedReads) {
        source.set_decoding(Decoding {
            md_nm: MdNm::AsStored,
            fields: Fields::all() - Fields::DATA - Fields::READ_GROUP - Fields::TEMPLATE_LENGTH,
            tags: Tags::Only(Vec::new()),
        });
    }

    /// Replaces these reads with those of `contig` overlapping `interval`.
    ///
    /// Duplicates, reads that failed the sequencer's checks, secondary alignments, unmapped reads
    /// and those of mapping quality 0 are left out, as are a pair's reads on different contigs
    /// that are not marked as properly paired.
    ///
    /// # Errors
    ///
    /// If the reads cannot be read, or one has no base qualities.
    pub fn load(&mut self, source: &mut IndexedReads, contig: &str, interval: Interval) -> io::Result<()> {
        self.reads.clear();
        self.seq.clear();
        self.qual.clear();
        self.ops.clear();
        self.names.clear();
        source.query(contig, i64::from(interval.start), i64::from(interval.end), |record| self.push(record))
    }

    fn push(&mut self, record: &bam::Record) -> io::Result<()> {
        let flags = record.flags();
        if flags.is_duplicate() || flags.is_qc_fail() || flags.is_secondary() || flags.is_unmapped() {
            return Ok(());
        }
        let mapping_quality = record.mapping_quality().map_or(255, u8::from);
        if mapping_quality < MIN_MAPPING_QUALITY {
            return Ok(());
        }
        if flags.is_segmented() && !flags.is_properly_segmented() {
            let mate = record.mate_reference_sequence_id().transpose()?;
            if mate.is_some() && mate != record.reference_sequence_id().transpose()? {
                return Ok(());
            }
        }
        let Some(start) = record.alignment_start().transpose()? else { return Ok(()) };
        let start = (usize::from(start) - 1) as u32;
        let name = record.name().map_or(&[][..], |name| name.as_ref());

        let sequence = record.sequence();
        let (seq_at, len) = (self.seq.len(), sequence.len());
        let packed = sequence.as_bytes();
        self.seq.reserve(len + 1);
        self.seq.extend(packed.iter().flat_map(|&byte| BASES[usize::from(byte)]));
        self.seq.truncate(seq_at + len);
        let quality = record.quality_scores();
        let quality = quality.as_bytes();
        if quality.len() != len || (len > 0 && quality[0] == 0xff) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "read {} has no base qualities, which DeepVariant's models need",
                    String::from_utf8_lossy(name)
                ),
            ));
        }
        self.qual.extend_from_slice(quality);

        let ops_at = self.ops.len();
        let mut covered = 0;
        for op in record.cigar().as_bytes().as_chunks::<4>().0 {
            let op = u32::from_le_bytes(*op);
            let len = op >> 4;
            let kind = match op & 15 {
                0 | 7 | 8 => OpKind::Match,
                1 => OpKind::Insertion,
                2 => OpKind::Deletion,
                3 => OpKind::Skip,
                4 => OpKind::SoftClip,
                5 => OpKind::HardClip,
                6 => OpKind::Pad,
                other => {
                    return Err(io::Error::new(io::ErrorKind::InvalidData, format!("CIGAR operation {other}")));
                }
            };
            covered += CigarOp { kind, len }.on_reference();
            match self.ops[ops_at..].last_mut() {
                Some(last) if last.kind == OpKind::Match && kind == OpKind::Match => last.len += len,
                _ => self.ops.push(CigarOp { kind, len }),
            }
        }

        let name_at = self.names.len();
        self.names.extend_from_slice(name);
        let number = u8::from(flags.is_segmented() && !flags.is_first_segment());
        self.reads.push(Stored {
            start,
            end: start + covered.max(1),
            seq: (seq_at, len as u32),
            ops: (ops_at, (self.ops.len() - ops_at) as u32),
            name: (name_at, name.len() as u32),
            key: BuildHasherDefault::<DefaultHasher>::default().hash_one((name, number)),
            mapping_quality,
            number,
            reverse: flags.is_reverse_complemented(),
            supplementary: flags.is_supplementary(),
        });
        Ok(())
    }

    /// The number of reads.
    #[must_use]
    pub fn len(&self) -> usize {
        self.reads.len()
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.reads.is_empty()
    }

    /// Read `i`.
    ///
    /// # Panics
    ///
    /// If there are not so many reads.
    #[must_use]
    pub fn get(&self, i: u32) -> Read<'_> {
        fn part<T>(all: &[T], (at, len): (usize, u32)) -> &[T] {
            &all[at..at + len as usize]
        }
        let read = &self.reads[i as usize];
        Read {
            start: read.start,
            end: read.end,
            seq: part(&self.seq, read.seq),
            qual: part(&self.qual, read.seq),
            ops: part(&self.ops, read.ops),
            name: part(&self.names, read.name),
            number: read.number,
            key: read.key,
            mapping_quality: read.mapping_quality,
            reverse: read.reverse,
            supplementary: read.supplementary,
        }
    }

    /// The reads of a partition, in the order DeepVariant holds them: those overlapping it, or a
    /// sample of 1,500 when there are more.
    #[must_use]
    pub fn of_partition(&self, partition: Interval) -> PartitionReads<'_> {
        let mut chosen: Vec<u32> = Vec::new();
        let mut random = None;
        let mut seen = 0;
        for (i, read) in self.reads.iter().enumerate() {
            if read.end <= partition.start || read.start >= partition.end {
                continue;
            }
            seen += 1;
            if chosen.len() < MAX_READS {
                chosen.push(i as u32);
                continue;
            }
            let place = random.get_or_insert_with(|| NumpyRandom::new(SAMPLE_SEED)).below(seen);
            if let Some(chosen) = chosen.get_mut(place as usize) {
                *chosen = i as u32;
            }
        }
        let last_named = self.last_named(&chosen);
        PartitionReads { reads: self, chosen, last_named }
    }

    /// For each of `chosen`, the last of them with its name and number, or nothing when all names
    /// differ.
    fn last_named(&self, chosen: &[u32]) -> Option<Vec<u32>> {
        let mut by_key: Vec<(u64, u32)> =
            (0..).zip(chosen).map(|(i, &read)| (self.reads[read as usize].key, i)).collect();
        by_key.sort_unstable();
        if by_key.windows(2).all(|w| w[0].0 != w[1].0) {
            return None;
        }
        let name = |i: u32| {
            let read = self.get(chosen[i as usize]);
            (read.name, read.number)
        };
        let mut last: Vec<u32> = (0..chosen.len() as u32).collect();
        for same in by_key.chunk_by(|a, b| a.0 == b.0).filter(|same| same.len() > 1) {
            // Different names can share a hash, so the names decide.
            for &(_, i) in same {
                let named = same.iter().rfind(|&&(_, j)| name(j) == name(i));
                last[i as usize] = named.map_or(i, |&(_, j)| j);
            }
        }
        Some(last)
    }
}

/// A partition's reads, in the order DeepVariant holds them.
#[derive(Clone, Debug)]
pub struct PartitionReads<'a> {
    reads: &'a Reads,
    chosen: Vec<u32>,
    last_named: Option<Vec<u32>>,
}

impl<'a> PartitionReads<'a> {
    /// The number of reads.
    #[must_use]
    pub fn len(&self) -> usize {
        self.chosen.len()
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.chosen.is_empty()
    }

    /// Read `i`.
    ///
    /// # Panics
    ///
    /// If there are not so many reads.
    #[must_use]
    pub fn get(&self, i: usize) -> Read<'a> {
        self.reads.get(self.chosen[i])
    }

    /// The reads, in order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = Read<'a>> + '_ {
        self.chosen.iter().map(|&i| self.reads.get(i))
    }

    /// Whether two alignments share a read's name and number, as a split read's do. DeepVariant
    /// knows reads by those, so of such alignments only the last counts where they meet.
    #[must_use]
    pub fn has_shared_names(&self) -> bool {
        self.last_named.is_some()
    }

    /// The last read with the name and number of read `i`: `i` itself unless names are shared.
    ///
    /// # Panics
    ///
    /// If there are not so many reads.
    #[must_use]
    pub fn last_named(&self, i: usize) -> usize {
        self.last_named.as_ref().map_or(i, |last| last[i] as usize)
    }
}

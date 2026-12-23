//! The aligned reads of a stretch of a contig, decoded once for the partitions they lie in.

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

/// The bytes of bases a stretch of a contig may leave room for in memory for the next one. Where a
/// genome's repeats are aligned to one place, a stretch can have many times those of others.
const KEPT_ROOM: usize = 64 << 20;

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

/// The reads DeepVariant uses in some partitions of a contig, in the file's order.
#[derive(Clone, Debug, Default)]
pub struct Reads {
    partitions: Vec<Sample>,
    reads: Vec<Stored>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    ops: Vec<CigarOp>,
    names: Vec<u8>,
}

/// The reads of a partition: all that overlap it, or a sample of [`MAX_READS`] when there are more,
/// drawn while they are read, so that the others need not be kept.
#[derive(Clone, Debug)]
struct Sample {
    partition: Interval,
    /// The places of the chosen reads among those kept.
    chosen: Vec<u32>,
    /// How many overlapped it so far.
    seen: u32,
    random: Option<NumpyRandom>,
}

impl Sample {
    fn new(partition: Interval) -> Self {
        Self { partition, chosen: Vec::new(), seen: 0, random: None }
    }

    /// Whether the next read that overlaps the partition is chosen, for now; if so, it will be kept
    /// at `place`.
    fn choose(&mut self, place: u32) -> bool {
        self.seen += 1;
        if self.chosen.len() < MAX_READS {
            self.chosen.push(place);
            return true;
        }
        let random = self.random.get_or_insert_with(|| NumpyRandom::new(SAMPLE_SEED));
        let replaced = self.chosen.get_mut(random.below(self.seen) as usize);
        replaced.map(|chosen| *chosen = place).is_some()
    }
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

    /// Replaces these reads with those of some `partitions` of `contig`, which are in order.
    ///
    /// Duplicates, reads that failed the sequencer's checks, secondary alignments, unmapped reads
    /// and those of mapping quality 0 are left out, as are a pair's reads on different contigs
    /// that are not marked as properly paired.
    ///
    /// # Errors
    ///
    /// If the reads cannot be read, one has no base qualities, or one's CIGAR does not fit its
    /// bases.
    pub fn load(&mut self, source: &mut IndexedReads, contig: &str, partitions: &[Interval]) -> io::Result<()> {
        self.start(partitions);
        let [Some(first), Some(last)] = [partitions.first(), partitions.last()] else { return Ok(()) };
        source.query(contig, i64::from(first.start), i64::from(last.end), |record| self.push(record))
    }

    /// Leaves no reads, and expects those of `partitions`.
    fn start(&mut self, partitions: &[Interval]) {
        self.partitions.clear();
        self.partitions.extend(partitions.iter().map(|&partition| Sample::new(partition)));
        self.reads.clear();
        for bytes in [&mut self.seq, &mut self.qual] {
            bytes.clear();
            bytes.shrink_to(KEPT_ROOM);
        }
        self.ops.clear();
        self.names.clear();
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
        let len = sequence.len();
        let quality = record.quality_scores();
        let quality = quality.as_bytes();
        let invalid = |what: std::fmt::Arguments<'_>| {
            let message = format!("read {} {what}", String::from_utf8_lossy(name));
            Err(io::Error::new(io::ErrorKind::InvalidData, message))
        };
        if quality.len() != len || (len > 0 && quality[0] == 0xff) {
            return invalid(format_args!("has no base qualities, which DeepVariant's models need"));
        }

        let ops_at = self.ops.len();
        let (mut covered, mut aligned) = (0, 0);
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
                other => return invalid(format_args!("has the unknown CIGAR operation {other}")),
            };
            let op = CigarOp { kind, len };
            covered += op.on_reference();
            aligned += op.on_read();
            match self.ops[ops_at..].last_mut() {
                Some(last) if last.kind == OpKind::Match && kind == OpKind::Match => last.len += len,
                _ => self.ops.push(op),
            }
        }
        if self.ops.len() > ops_at && aligned as usize != len {
            return invalid(format_args!("has {len} bases, but its CIGAR is of {aligned}"));
        }
        let end = start + covered.max(1);

        let place = self.reads.len() as u32;
        let mut is_chosen = false;
        for sample in &mut self.partitions {
            if start < sample.partition.end && end > sample.partition.start {
                is_chosen |= sample.choose(place);
            }
        }
        if !is_chosen {
            self.ops.truncate(ops_at);
            return Ok(());
        }

        let seq_at = self.seq.len();
        self.seq.reserve(len + 1);
        self.seq.extend(sequence.as_bytes().iter().flat_map(|&byte| BASES[usize::from(byte)]));
        self.seq.truncate(seq_at + len);
        self.qual.extend_from_slice(quality);
        let name_at = self.names.len();
        self.names.extend_from_slice(name);
        let number = u8::from(flags.is_segmented() && !flags.is_first_segment());
        self.reads.push(Stored {
            start,
            end,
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

    /// Read `i` of those kept.
    fn get(&self, i: u32) -> Read<'_> {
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

    /// The reads of partition `i`, in the order DeepVariant holds them: those overlapping it, or a
    /// sample of 1,500 when there are more.
    ///
    /// # Panics
    ///
    /// If there are not so many partitions.
    #[must_use]
    pub fn of_partition(&self, i: usize) -> PartitionReads<'_> {
        let chosen = &self.partitions[i].chosen;
        PartitionReads { reads: self, chosen, last_named: self.last_named(chosen) }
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
    chosen: &'a [u32],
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

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A contig of `len` bases, no stretch of which is like another.
    pub(crate) fn contig(len: usize) -> Vec<u8> {
        let mut state = 7_u32;
        let mut next = || {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            b"ACGT"[(state >> 16) as usize % 4]
        };
        (0..len).map(|_| next()).collect()
    }

    /// An alignment to make a BAM record of.
    #[derive(Clone, Debug)]
    pub(crate) struct Made {
        pub(crate) name: String,
        pub(crate) start: u32,
        pub(crate) flags: u16,
        pub(crate) mapping_quality: u8,
        /// The operations' lengths and letters.
        cigar: Vec<(u32, char)>,
        seq: Vec<u8>,
        qual: Vec<u8>,
    }

    impl Made {
        /// A read called `name` that has `contig`'s bases where `cigar` aligns it, from `start` on,
        /// and Ts where it has others, all of quality 40.
        pub(crate) fn along(contig: &[u8], name: &str, start: u32, cigar: &str) -> Self {
            let (mut ops, mut seq, mut at) = (Vec::new(), Vec::new(), start as usize);
            for op in cigar.split_inclusive(|c: char| c.is_ascii_alphabetic() || c == '=') {
                let (len, letter) = op.split_at(op.len() - 1);
                let len: usize = len.parse().expect("a length");
                match letter {
                    "M" | "=" | "X" => seq.extend_from_slice(&contig[at..at + len]),
                    "I" | "S" => seq.resize(seq.len() + len, b'T'),
                    _ => {}
                }
                at += if matches!(letter, "M" | "=" | "X" | "D" | "N") { len } else { 0 };
                ops.push((len as u32, letter.chars().next().expect("a letter")));
            }
            let qual = vec![40; seq.len()];
            Self { name: name.to_owned(), start, flags: 0, mapping_quality: 60, cigar: ops, seq, qual }
        }

        /// The same, with `base` of the given quality `offset` bases into it.
        pub(crate) fn with(mut self, offset: usize, base: u8, quality: u8) -> Self {
            (self.seq[offset], self.qual[offset]) = (base, quality);
            self
        }

        /// Its BAM record, on the first contig of a header.
        fn record(&self) -> bam::Record {
            let code = |base: u8| BASES[..16].iter().position(|pair| pair[1] == base).expect("a base") as u8;
            let mut bytes = Vec::new();
            bytes.extend(0_i32.to_le_bytes());
            bytes.extend((self.start as i32).to_le_bytes());
            bytes.extend([self.name.len() as u8 + 1, self.mapping_quality]);
            bytes.extend(0_u16.to_le_bytes());
            bytes.extend((self.cigar.len() as u16).to_le_bytes());
            bytes.extend(self.flags.to_le_bytes());
            bytes.extend((self.seq.len() as u32).to_le_bytes());
            // The mate's contig and position, and the template's length.
            bytes.extend([-1_i32, -1, 0].map(i32::to_le_bytes).as_flattened());
            bytes.extend(self.name.as_bytes());
            bytes.push(0);
            for &(len, letter) in &self.cigar {
                let kind = "MIDNSHP=X".find(letter).expect("an operation") as u32;
                bytes.extend((len << 4 | kind).to_le_bytes());
            }
            bytes.extend(self.seq.chunks(2).map(|pair| code(pair[0]) << 4 | pair.get(1).map_or(0, |&base| code(base))));
            bytes.extend(&self.qual);
            bam::Record::try_from(bytes).expect("a BAM record")
        }
    }

    /// The reads `made`, in this order, as [`Reads::load`] would have them for `partitions`.
    pub(crate) fn load(partitions: &[Interval], made: &[Made]) -> Reads {
        let mut reads = Reads::default();
        reads.start(partitions);
        made.iter().for_each(|made| reads.push(&made.record()).expect("a read"));
        reads
    }

    fn names<'a>(reads: &PartitionReads<'a>) -> Vec<&'a str> {
        reads.iter().map(|read| std::str::from_utf8(read.name).expect("text")).collect()
    }

    #[test]
    fn a_read_is_as_its_record_has_it() {
        use OpKind::{Deletion, HardClip, Insertion, Match, SoftClip};
        let contig = contig(100);
        let mut made = Made::along(&contig, "one", 10, "3H2S3=1X4M2I5M1D6M").with(3, b'N', 7);
        made.flags = 0x10 | 0x800;
        made.mapping_quality = 3;
        let reads = load(&[Interval { start: 0, end: 100 }], &[made]);
        let reads = reads.of_partition(0);
        assert_eq!(reads.len(), 1);
        let read = reads.get(0);
        assert_eq!((read.start, read.end), (10, 30));
        assert_eq!((read.name, read.number, read.mapping_quality), (&b"one"[..], 0, 3));
        assert!(read.reverse && read.supplementary);
        let ops: Vec<_> = read.ops.iter().map(|op| (op.kind, op.len)).collect();
        let expected =
            [(HardClip, 3), (SoftClip, 2), (Match, 8), (Insertion, 2), (Match, 5), (Deletion, 1), (Match, 6)];
        assert_eq!(ops, expected);
        let aligned = |from: usize, to: usize| &contig[from..to];
        let seq =
            [b"TT", aligned(10, 11), b"N", aligned(12, 18), b"TT", aligned(18, 23), aligned(24, 30)] as [&[u8]; 7];
        let seq = seq.concat();
        assert_eq!(read.seq, seq);
        assert_eq!((read.qual.len(), read.qual[3]), (seq.len(), 7));
    }

    #[test]
    fn reads_that_cannot_be_used_are_left_out() {
        let contig = contig(100);
        let read = |name: &str, flags: u16, mapping_quality: u8| {
            let mut made = Made::along(&contig, name, 20, "50M");
            (made.flags, made.mapping_quality) = (flags, mapping_quality);
            made
        };
        let made = [
            read("unmapped", 0x4, 60),
            read("secondary", 0x100, 60),
            read("failed", 0x200, 60),
            read("duplicate", 0x400, 60),
            read("anywhere", 0, 0),
            read("split", 0x800, 1),
            read("good", 0, 60),
        ];
        let partitions = [(0, 20), (20, 60), (60, 70), (70, 100)].map(|(start, end)| Interval { start, end });
        let reads = load(&partitions, &made);
        let names: Vec<_> = (0..4).map(|i| names(&reads.of_partition(i))).collect();
        assert_eq!(names, [vec![], vec!["split", "good"], vec!["split", "good"], vec![]]);
    }

    #[test]
    fn a_read_without_its_qualities_or_bases_is_refused() {
        let refusal = |change: fn(&mut Made)| {
            let mut made = Made::along(&contig(100), "bare", 20, "4S50M");
            change(&mut made);
            let mut reads = Reads::default();
            reads.start(&[Interval { start: 0, end: 100 }]);
            reads.push(&made.record()).expect_err("a read that cannot be used").to_string()
        };
        let no_qualities = refusal(|made| made.qual.fill(0xff));
        assert_eq!(no_qualities, "read bare has no base qualities, which DeepVariant's models need");
        let no_bases = refusal(|made| (made.seq, made.qual) = (Vec::new(), Vec::new()));
        assert_eq!(no_bases, "read bare has 0 bases, but its CIGAR is of 54");
        let other_bases = refusal(|made| made.cigar[1].0 += 1);
        assert_eq!(other_bases, "read bare has 54 bases, but its CIGAR is of 55");
    }

    #[test]
    fn alignments_of_one_read_count_as_the_last() {
        let contig = contig(100);
        let made = ["a", "b", "a", "c", "a"].map(|name| Made::along(&contig, name, 20, "50M"));
        let reads = load(&[Interval { start: 0, end: 100 }], &made);
        let reads = reads.of_partition(0);
        assert!(reads.has_shared_names());
        assert_eq!((0..5).map(|i| reads.last_named(i)).collect::<Vec<_>>(), [4, 1, 4, 3, 4]);
        let reads = load(&[Interval { start: 0, end: 100 }], &made[..2]);
        assert!(!reads.of_partition(0).has_shared_names());
    }

    #[test]
    fn a_crowded_partition_keeps_a_sample() {
        let contig = contig(300);
        let mut made: Vec<Made> =
            (0..2_000).map(|i| Made::along(&contig, &i.to_string(), 10 + i / 50, "50M")).collect();
        made.extend((2_000..2_003).map(|i| Made::along(&contig, &i.to_string(), 80, "50M")));
        let partitions = [(0, 100), (100, 200)].map(|(start, end)| Interval { start, end });
        let reads = load(&partitions, &made);

        // What is drawn from a list of all: each read after the first 1,500 takes the place of one
        // of them if the number drawn for it is one's place.
        let mut expected: Vec<usize> = (0..MAX_READS).collect();
        let mut random = NumpyRandom::new(SAMPLE_SEED);
        for i in MAX_READS..made.len() {
            if let Some(kept) = expected.get_mut(random.below(i as u32 + 1) as usize) {
                *kept = i;
            }
        }
        let crowded = reads.of_partition(0);
        assert_eq!(names(&crowded), expected.iter().map(usize::to_string).collect::<Vec<_>>());
        for (read, &i) in crowded.iter().zip(&expected) {
            assert_eq!((read.start, read.seq), (made[i].start, &made[i].seq[..]));
        }
        assert_eq!(names(&reads.of_partition(1)), ["2000", "2001", "2002"]);
        assert!(reads.reads.len() < made.len(), "reads that are not drawn are not kept");
    }
}

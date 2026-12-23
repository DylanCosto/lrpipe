//! The images the main network looks at (DeepVariant's `ExamplesGenerator` and
//! `PileupImageEncoderNative`): the reads around a candidate, one row each, beside the reference
//! and, where an allele is not one base, beside each alternate allele's haplotype.

use crate::alleles::{AlleleSet, Candidate, Supports};
use crate::reads::{CigarOp, OpKind, PartitionReads, Read};
use crate::realign::{Haplotype, Placement};
use crate::regions::Interval;
use crate::rng::shuffled;

/// Rows of an image: the reference's, then one a read.
pub const HEIGHT: usize = 100;

/// Columns: the reference base the candidate starts at, and 73 on either side.
pub const WIDTH: usize = 147;

/// What each pixel tells: the base, its quality, the read's mapping quality and strand, whether it
/// supports the alleles asked about, whether the base differs from the reference, the read's
/// haplotype and whether it is a supplementary alignment; then whether the base differs from the
/// first allele's haplotype, and from the second's.
pub const CHANNELS: usize = 10;

/// The bytes of an image: rows of columns of channels.
pub const IMAGE_BYTES: usize = HEIGHT * ROW_BYTES;

/// The bytes of one of its rows.
pub const ROW_BYTES: usize = WIDTH * CHANNELS;

/// The columns before the candidate's.
const BEFORE: u32 = (WIDTH / 2) as u32;

/// Rows that show the reference.
const REFERENCE_ROWS: usize = 5;

/// Reads an image shows at most.
const MAX_READS: usize = HEIGHT - REFERENCE_ROWS;

/// Reads this many bases from the candidate still count as overlapping it.
const NEAR: u32 = 5;

/// Reference bases a read must cover within the image.
const MIN_COVERED: u32 = 15;

/// The base quality below which a read is left out if it is that of its base at the candidate.
const MIN_BASE_QUALITY: u8 = 10;

/// The seed DeepVariant draws each image's reads with.
const SAMPLE_SEED: u64 = 2_101_079_370;

/// `value` of `cap` as a colour, in DeepVariant's single precision.
const fn scaled(value: u8, cap: u8) -> u8 {
    let value = if value > cap { cap } else { value };
    (254.0_f32 * (value as f32 / cap as f32)) as u8
}

/// The colours of base qualities, which are capped at 40.
const QUALITY: [u8; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = scaled(i as u8, 40);
        i += 1;
    }
    table
};

/// The colours of bases; anything else, as the mark of a gap, is black.
const BASE: [u8; 256] = {
    let mut table = [0; 256];
    table[b'A' as usize] = 250;
    table[b'G' as usize] = 180;
    table[b'T' as usize] = 100;
    table[b'C' as usize] = 30;
    table
};

const FORWARD: u8 = 70;
const REVERSE: u8 = 240;
const SAME: u8 = 50;
const DIFFERENT: u8 = 254;
const YES: u8 = 254;
const NO: u8 = 152;

/// Where the channel that depends on the alleles asked about lies in a pixel.
const SUPPORT_SHIFT: u32 = 32;

/// The first eight channels of a pixel, the first in the lowest byte.
type Pixel = u64;

/// A pixel of the rows that show the reference.
fn reference_pixel(base: u8) -> Pixel {
    Pixel::from_le_bytes([BASE[usize::from(base)], 254, 254, FORWARD, NO, SAME, 0, 0])
}

/// The channels of a read's pixels that are the same all along it.
fn read_pixel(read: &Read<'_>, phase: u8) -> Pixel {
    let strand = if read.reverse { REVERSE } else { FORWARD };
    let supplementary = if read.supplementary { YES } else { NO };
    Pixel::from_le_bytes([0, 0, scaled(read.mapping_quality, 60), strand, 0, 0, scaled(phase, 2), supplementary])
}

/// How far along a read the images have come. Candidates are drawn in order, so what lies before
/// one's image is passed once.
#[derive(Clone, Copy, Debug)]
struct Cursor {
    op: usize,
    /// The reference base the operation starts at.
    at: u32,
    /// The read's base the operation starts at.
    offset: u32,
}

/// The part of a read an image could show (`TrimRead`).
#[derive(Clone, Copy, Debug)]
struct Trimmed {
    /// The read, by its place in the partition's.
    read: u32,
    /// The reference base it starts at.
    position: u32,
    /// Its first base.
    offset: u32,
    /// Its bases, clipped ones included.
    len: u32,
    /// Where its operations are among those of all.
    ops: (usize, usize),
}

/// One read as it is aligned to a sequence and drawn against it.
struct Aligned<'a> {
    /// The reference base it starts at.
    position: u32,
    ops: &'a [CigarOp],
    seq: &'a [u8],
    qual: &'a [u8],
}

impl Aligned<'_> {
    /// Calls `draw` with each stretch an image shows of the read, from the reference base `left`
    /// on: the column it starts at, and its bases and their qualities. A gap is one column, of the
    /// base before it, and `None` for its base.
    fn for_each(&self, left: i64, mut draw: impl FnMut(usize, Option<&[u8]>, &[u8])) {
        let (mut column, mut offset) = (i64::from(self.position) - left, 0_usize);
        for op in self.ops {
            let len = op.len as usize;
            match op.kind {
                OpKind::Match => {
                    let from = (-column).clamp(0, len as i64) as usize;
                    let to = (WIDTH as i64 - column).clamp(0, len as i64) as usize;
                    if from < to {
                        let shown = offset + from..offset + to;
                        draw((column + from as i64) as usize, Some(&self.seq[shown.clone()]), &self.qual[shown]);
                    }
                    column += len as i64;
                    offset += len;
                }
                OpKind::Insertion | OpKind::Deletion => {
                    let is_insertion = op.kind == OpKind::Insertion;
                    // An insertion takes the quality of its first base, a deletion that of the base
                    // before it.
                    let quality = if is_insertion { Some(offset) } else { offset.checked_sub(1) };
                    let anchored = !is_insertion || column + left > 0;
                    if let Some(at) = quality
                        && anchored
                        && (1..=WIDTH as i64).contains(&column)
                        && at < self.qual.len()
                    {
                        draw((column - 1) as usize, None, &self.qual[at..=at]);
                    }
                    if is_insertion { offset += len } else { column += len as i64 }
                }
                OpKind::SoftClip => offset += len,
                OpKind::Skip => column += len as i64,
                OpKind::HardClip | OpKind::Pad => {}
            }
        }
    }

    /// Whether what the read shows at the candidate is of too low quality for it to be drawn.
    fn is_doubtful(&self, left: i64) -> bool {
        let mut doubtful = false;
        self.for_each(left, |column, _, qualities| {
            let at_candidate = (BEFORE as usize).checked_sub(column).and_then(|i| qualities.get(i));
            doubtful |= at_candidate.is_some_and(|&quality| quality < MIN_BASE_QUALITY);
        });
        doubtful
    }
}

/// The rows that show how the reads differ from one alternate allele's haplotype.
type Differences = Vec<[u8; WIDTH]>;

/// Images, one after another, each without the rows at its bottom that show no read: black ones,
/// all 0.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Drawn {
    /// How many rows each image has.
    pub rows: Vec<u8>,
    /// Those rows, [`ROW_BYTES`] each.
    pub pixels: Vec<u8>,
}

impl Drawn {
    /// Leaves no image.
    pub fn clear(&mut self) {
        self.rows.clear();
        self.pixels.clear();
    }
}

/// Draws the images of a partition's candidates.
#[derive(Debug)]
pub struct Images<'a> {
    reads: &'a PartitionReads<'a>,
    /// Each read's haplotype, if they could be told apart.
    phases: Option<&'a [u8]>,
    /// The contig's bases, in upper case.
    contig: &'a [u8],
    cursors: Vec<Cursor>,
    /// For each read, the alternate allele it supports at the candidate being drawn.
    supports: Vec<Option<u8>>,
    trimmed: Vec<Trimmed>,
    ops: Vec<CigarOp>,
}

impl<'a> Images<'a> {
    /// Prepares to draw the candidates of a partition with these reads.
    #[must_use]
    pub fn new(reads: &'a PartitionReads<'a>, phases: Option<&'a [u8]>, contig: &'a [u8]) -> Self {
        Self {
            reads,
            phases,
            contig,
            cursors: reads.iter().map(|read| Cursor { op: 0, at: read.start, offset: 0 }).collect(),
            supports: vec![None; reads.len()],
            trimmed: Vec::new(),
            ops: Vec::new(),
        }
    }

    /// Adds an image of `candidate` to `out` for each of `sets`.
    ///
    /// Candidates must be given in order.
    pub fn draw(&mut self, candidate: &Candidate, sets: &[AlleleSet], out: &mut Drawn) {
        self.trim(candidate);
        for support in &candidate.support {
            if let Supports::Alternate(allele) = support.allele {
                self.supports[support.read as usize] = Some(allele);
            }
        }

        let left = i64::from(candidate.start) - i64::from(BEFORE);
        let reference: [u8; WIDTH] = std::array::from_fn(|column| {
            let base = usize::try_from(left + column as i64).ok().and_then(|at| self.contig.get(at));
            base.copied().unwrap_or(b'N')
        });
        let shown = self.shown(left, |i| (i, self.aligned(&self.trimmed[i])), self.trimmed.len());
        let rows: Vec<(Option<u8>, [Pixel; WIDTH])> = shown
            .iter()
            .map(|&i| {
                let trimmed = &self.trimmed[i];
                let supports = self.supports[self.reads.last_named(trimmed.read as usize)];
                (supports, self.row(trimmed, left, &reference))
            })
            .collect();

        let is_gapped = candidate.reference.len() > 1 || candidate.alternates.iter().any(|a| a.len() > 1);
        let mut differences: Vec<Option<Option<Differences>>> = vec![None; candidate.alternates.len()];
        for &set in sets {
            let mut beside = [None, None];
            if is_gapped {
                for (slot, allele) in beside.iter_mut().zip(set.alleles()) {
                    let allele = usize::from(allele);
                    if differences[allele].is_none() {
                        differences[allele] = Some(self.differences(candidate, &candidate.alternates[allele], left));
                    }
                    *slot = Some(allele);
                }
            }
            // Where a haplotype is too short to fill an image, neither it nor the next is shown;
            // one alone is shown twice.
            let [first, second] = beside.map(|allele| allele.and_then(|a| differences[a].as_ref()?.as_ref()));
            let second = first.and(second.or(first));
            write(set, &reference, &rows, first, second, out);
        }

        for support in &candidate.support {
            self.supports[support.read as usize] = None;
        }
    }

    /// Cuts the reads near `candidate` to what its image could show.
    fn trim(&mut self, candidate: &Candidate) {
        let near = Interval { start: candidate.start.saturating_sub(NEAR), end: candidate.end() + NEAR };
        let window = Interval {
            start: candidate.start.saturating_sub(BEFORE),
            end: (candidate.end() + BEFORE).min(self.contig.len() as u32),
        };
        self.trimmed.clear();
        self.ops.clear();
        for (i, read) in self.reads.iter().enumerate() {
            if read.start >= near.end || read.end <= near.start {
                continue;
            }
            let cursor = &mut self.cursors[i];
            while let Some(op) = read.ops.get(cursor.op)
                && cursor.at < window.start
                && cursor.at + op.on_reference() <= window.start
            {
                cursor.at += op.on_reference();
                cursor.offset += op.on_read();
                cursor.op += 1;
            }
            // Of an operation the window starts within, the rest is kept.
            let mut passed = window.start.saturating_sub(cursor.at);
            let position = read.start.max(window.start);
            let from = self.ops.len();
            let mut offset = None;
            let (mut left, mut covered, mut len) = (window.end - position, 0, 0);
            for op in &read.ops[cursor.op..] {
                let mut kept = CigarOp { len: op.len - passed, ..*op };
                offset.get_or_insert(cursor.offset + CigarOp { len: passed, ..*op }.on_read());
                passed = 0;
                let is_last = kept.on_reference() > left;
                if is_last {
                    kept.len = left;
                }
                self.ops.push(kept);
                left -= kept.on_reference();
                covered += kept.on_reference();
                len += kept.on_read();
                if is_last {
                    break;
                }
            }
            if covered < MIN_COVERED || len == 0 {
                self.ops.truncate(from);
                continue;
            }
            let offset = offset.unwrap_or(cursor.offset);
            self.trimmed.push(Trimmed { read: i as u32, position, offset, len, ops: (from, self.ops.len()) });
        }
    }

    /// A trimmed read's bases.
    fn bases(&self, trimmed: &Trimmed) -> &'a [u8] {
        let read = self.reads.get(trimmed.read as usize);
        &read.seq[trimmed.offset as usize..(trimmed.offset + trimmed.len) as usize]
    }

    /// A trimmed read as it is aligned to the reference.
    fn aligned(&self, trimmed: &Trimmed) -> Aligned<'_> {
        self.aligned_at(trimmed, trimmed.position, &self.ops[trimmed.ops.0..trimmed.ops.1])
    }

    /// A trimmed read as it is aligned elsewhere.
    fn aligned_at<'s>(&self, trimmed: &Trimmed, position: u32, ops: &'s [CigarOp]) -> Aligned<'s>
    where
        'a: 's,
    {
        let read = self.reads.get(trimmed.read as usize);
        let bases = trimmed.offset as usize..(trimmed.offset + trimmed.len) as usize;
        Aligned { position, ops, seq: &read.seq[bases.clone()], qual: &read.qual[bases] }
    }

    /// The reads an image shows, of `count`, in its order: those drawn first if there are too
    /// many, then by haplotype, by where they start, and by name. `at(i)` gives the number among
    /// the trimmed of the `i`th and how it is aligned.
    fn shown<'s>(&self, left: i64, at: impl Fn(usize) -> (usize, Aligned<'s>), count: usize) -> Vec<usize> {
        let sample = (count > MAX_READS).then(|| shuffled(count, SAMPLE_SEED));
        let mut shown: Vec<(u8, usize)> = (0..count)
            .map(|i| sample.as_ref().map_or(i, |sample| sample[i] as usize))
            .filter(|&i| !at(i).1.is_doubtful(left))
            .take(MAX_READS)
            .map(|i| (self.phase(&self.trimmed[at(i).0]), i))
            .collect();
        shown.sort_by(|a, b| {
            let read = |i: usize| self.reads.get(self.trimmed[at(i).0].read as usize);
            a.0.cmp(&b.0).then_with(|| {
                let (a, b) = (read(a.1), read(b.1));
                (a.start, a.name, a.number).cmp(&(b.start, b.name, b.number))
            })
        });
        shown.into_iter().map(|(_, i)| i).collect()
    }

    /// The haplotype of a read, 0 if it has none.
    fn phase(&self, trimmed: &Trimmed) -> u8 {
        self.phases.map_or(0, |phases| phases[trimmed.read as usize])
    }

    /// A read's row of pixels, but for what depends on the alleles asked about.
    fn row(&self, trimmed: &Trimmed, left: i64, reference: &[u8; WIDTH]) -> [Pixel; WIDTH] {
        let same = read_pixel(&self.reads.get(trimmed.read as usize), self.phase(trimmed));
        let pixel = |base: u8, quality: u8, differs: u8| {
            same | Pixel::from_le_bytes([base, QUALITY[usize::from(quality)], 0, 0, 0, differs, 0, 0])
        };
        let mut row = [0; WIDTH];
        self.aligned(trimmed).for_each(left, |column, bases, qualities| match bases {
            Some(bases) => {
                let pixels = row[column..].iter_mut().zip(&reference[column..]);
                for (((out, &expected), &base), &quality) in pixels.zip(bases).zip(qualities) {
                    let differs = if base == expected { SAME } else { DIFFERENT };
                    *out = pixel(BASE[usize::from(base)], quality, differs);
                }
            }
            None => row[column] = pixel(0, qualities[0], DIFFERENT),
        });
        row
    }

    /// How the reads differ from the reference with `alternate` in it, or `None` if that is
    /// shorter than an image (`CreateAltAlignedImages`).
    fn differences(&self, candidate: &Candidate, alternate: &[u8], left: i64) -> Option<Differences> {
        let start = candidate.start.saturating_sub(BEFORE);
        let end = (candidate.end() + BEFORE).min(self.contig.len() as u32);
        let mut bases = self.contig[start as usize..candidate.start as usize].to_vec();
        bases.extend_from_slice(alternate);
        bases.extend_from_slice(&self.contig[candidate.end() as usize..end as usize]);
        if bases.len() < WIDTH {
            return None;
        }
        let haplotype = Haplotype::new(bases);
        // Reads with the same bases lie on it alike.
        let mut distinct: Vec<&[u8]> = Vec::new();
        let numbers: Vec<usize> = self
            .trimmed
            .iter()
            .map(|trimmed| {
                let read = self.bases(trimmed);
                distinct.iter().position(|&bases| bases == read).unwrap_or_else(|| {
                    distinct.push(read);
                    distinct.len() - 1
                })
            })
            .collect();
        let places = haplotype.place(&distinct);
        let placed: Vec<(usize, &Placement)> = numbers
            .iter()
            .map(|&n| &places[n])
            .enumerate()
            .filter(|(_, place)| **place != Placement::Nowhere)
            .collect();
        let at = |i: usize| {
            let (i, place) = placed[i];
            let trimmed = &self.trimmed[i];
            let aligned = match place {
                Placement::At(position, ops) => self.aligned_at(trimmed, start + position, ops),
                _ => self.aligned(trimmed),
            };
            (i, aligned)
        };
        let shown = self.shown(left, at, placed.len());
        let row = |i: usize| {
            let mut row = [0; WIDTH];
            at(i).1.for_each(left, |column, bases, _| match bases {
                Some(bases) => {
                    let expected = &haplotype.bases()[column..WIDTH];
                    for ((out, expected), base) in row[column..].iter_mut().zip(expected).zip(bases) {
                        *out = if base == expected { SAME } else { DIFFERENT };
                    }
                }
                None => row[column] = DIFFERENT,
            });
            row
        };
        Some(shown.into_iter().map(row).collect())
    }
}

/// Adds the image that asks about `set` to `out`.
fn write(
    set: AlleleSet,
    reference: &[u8; WIDTH],
    rows: &[(Option<u8>, [Pixel; WIDTH])],
    first: Option<&Differences>,
    second: Option<&Differences>,
    out: &mut Drawn,
) {
    let count = rows.len().max(first.map_or(0, Vec::len)).max(second.map_or(0, Vec::len));
    out.rows.push((REFERENCE_ROWS + count) as u8);
    let from = out.pixels.len();
    out.pixels.resize(from + (REFERENCE_ROWS + count) * ROW_BYTES, 0);
    let (top, read_rows) = out.pixels[from..].split_at_mut(REFERENCE_ROWS * ROW_BYTES);
    let beside = |differences: Option<&Differences>| [if differences.is_some() { SAME } else { 0 }; WIDTH];
    let (own, others) = top.split_at_mut(ROW_BYTES);
    write_row(own, &reference.map(reference_pixel), 0, &beside(first), &beside(second));
    others.as_chunks_mut::<ROW_BYTES>().0.iter_mut().for_each(|row| row.copy_from_slice(own));

    let row_of = |differences: Option<&Differences>, i: usize| differences.and_then(|d| d.get(i)).copied();
    for (i, out) in read_rows.as_chunks_mut::<ROW_BYTES>().0.iter_mut().enumerate() {
        let (supports, pixels) = rows.get(i).map_or((None, &[0; WIDTH]), |(supports, pixels)| (*supports, pixels));
        let support = if supports.is_some_and(|allele| set.contains(allele)) { YES } else { NO };
        let [first, second] = [first, second].map(|differences| row_of(differences, i).unwrap_or([0; WIDTH]));
        write_row(out, pixels, support, &first, &second);
    }
}

/// Writes a row of `pixels` whose read supports the alleles asked about as `support` tells, beside
/// how it differs from their haplotypes.
fn write_row(out: &mut [u8], pixels: &[Pixel; WIDTH], support: u8, first: &[u8; WIDTH], second: &[u8; WIDTH]) {
    let support = Pixel::from(support) << SUPPORT_SHIFT;
    let pixels = pixels.iter().zip(first).zip(second);
    for (out, ((&pixel, &first), &second)) in out.as_chunks_mut::<CHANNELS>().0.iter_mut().zip(pixels) {
        // Where the read has no base, all is black.
        let pixel = if pixel == 0 { 0 } else { pixel | support };
        out[..8].copy_from_slice(&pixel.to_le_bytes());
        [out[8], out[9]] = [first, second];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alleles::tests::{candidates, other};
    use crate::phasing::tests::{INTERVAL, two_haplotypes};
    use crate::reads::tests::{Made, contig, load};

    /// The pixels of row `row` of the only image in `drawn`.
    fn row(drawn: &Drawn, row: usize) -> &[[u8; CHANNELS]] {
        assert_eq!(drawn.rows.len(), 1, "one image");
        assert_eq!(drawn.pixels.len(), usize::from(drawn.rows[0]) * ROW_BYTES);
        drawn.pixels[row * ROW_BYTES..][..ROW_BYTES].as_chunks().0
    }

    /// The image of the only allele of `candidate`.
    fn image(images: &mut Images<'_>, candidate: &Candidate) -> Drawn {
        let mut drawn = Drawn::default();
        images.draw(candidate, &AlleleSet::all(1).collect::<Vec<_>>(), &mut drawn);
        drawn
    }

    #[test]
    fn an_image_shows_the_reference_and_then_the_reads_by_haplotype() {
        let contig = contig(500);
        let reads = two_haplotypes(&contig, &[200, 250]);
        let reads = reads.of_partition(0);
        let phases = [2, 1, 2, 1, 2, 1];
        let candidates = candidates(INTERVAL, &reads, &contig);
        let drawn = image(&mut Images::new(&reads, Some(&phases), &contig), &candidates[0]);
        assert_eq!(drawn.rows, [5 + 6], "no row for a read that is not there");

        // The candidate at 200 is in column 73, that at 250 in column 123.
        let base = |column: usize| BASE[usize::from(contig[200 - 73 + column])];
        for shown in 0..5 {
            for (column, pixel) in row(&drawn, shown).iter().enumerate() {
                assert_eq!(*pixel, [base(column), 254, 254, 70, 152, 50, 0, 0, 0, 0], "column {column}");
            }
        }
        // The second, fourth and sixth read, then the first, third and fifth, with the allele.
        for (shown, (strand, support, phase)) in
            [(70, 152, 127), (240, 152, 127), (70, 152, 127), (70, 254, 254), (70, 254, 254), (70, 254, 254)]
                .into_iter()
                .enumerate()
        {
            for (column, pixel) in row(&drawn, 5 + shown).iter().enumerate() {
                let differs = phase == 254 && [73, 123].contains(&column);
                let base = if differs { BASE[usize::from(other(contig[200 - 73 + column]))] } else { base(column) };
                let expected = [base, 254, 254, strand, support, if differs { 254 } else { 50 }, phase, 152, 0, 0];
                assert_eq!(*pixel, expected, "read {shown}, column {column}");
            }
        }
    }

    #[test]
    fn beside_an_insertion_reads_are_compared_with_its_haplotype() {
        let contig = contig(500);
        let cigar = |i: usize| if i.is_multiple_of(2) { "101M2I197M" } else { "300M" };
        let made: Vec<Made> = (0..6).map(|i| Made::along(&contig, &format!("r{i}"), 100, cigar(i))).collect();
        let reads = load(&[INTERVAL], &made);
        let reads = reads.of_partition(0);
        let candidates = candidates(INTERVAL, &reads, &contig);
        assert_eq!((candidates.len(), candidates[0].start, candidates[0].alternates[0].len()), (1, 200, 3));
        let drawn = image(&mut Images::new(&reads, None, &contig), &candidates[0]);
        assert_eq!(drawn.rows, [5 + 6]);
        let beside = |shown: usize| row(&drawn, shown).iter().map(|pixel| [pixel[8], pixel[9]]).collect::<Vec<_>>();
        assert_eq!(beside(0), [[SAME; 2]; WIDTH], "the only allele stands for the second too");
        for i in 0..6 {
            let differs = beside(5 + i).iter().any(|&[first, _]| first == DIFFERENT);
            assert_eq!(differs, !i.is_multiple_of(2), "read {i}");
        }
        // The inserted bases take one column, that of the base before them.
        assert_eq!(row(&drawn, 5)[73][..2], [0, 254]);
    }

    #[test]
    fn an_image_has_room_for_95_reads() {
        let contig = contig(500);
        let read = |i: usize| {
            let made = Made::along(&contig, &format!("r{i:03}"), 100, "300M");
            if i.is_multiple_of(2) { made.with(100, other(contig[200]), 40) } else { made }
        };
        for (count, rows) in [(94, 99), (95, 100), (240, 100)] {
            let reads = load(&[INTERVAL], &(0..count).map(read).collect::<Vec<_>>());
            let reads = reads.of_partition(0);
            let candidates = candidates(INTERVAL, &reads, &contig);
            let drawn = image(&mut Images::new(&reads, None, &contig), &candidates[0]);
            assert_eq!(drawn.rows, [rows], "{count} reads");
        }
    }

    #[test]
    fn a_read_of_low_quality_at_the_candidate_is_not_shown() {
        let contig = contig(500);
        let read = |i: usize| {
            let made = Made::along(&contig, &format!("r{i}"), 100, "300M");
            if i < 2 { made.with(100, other(contig[200]), 40) } else { made }
        };
        let mut made: Vec<Made> = (0..5).map(read).collect();
        made[4] = read(4).with(100, contig[200], 9);
        let reads = load(&[INTERVAL], &made);
        let reads = reads.of_partition(0);
        let candidates = candidates(INTERVAL, &reads, &contig);
        let drawn = image(&mut Images::new(&reads, None, &contig), &candidates[0]);
        assert_eq!(drawn.rows, [5 + 4]);
    }
}

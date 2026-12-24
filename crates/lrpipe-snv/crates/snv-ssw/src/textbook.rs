//! Where the best alignment starts and ends by the textbook, for much less work than the passes of
//! the library (`x86`), which overlook some alignments and so can find other ends.
//!
//! What they overlook are alignments in which an insertion and a deletion lie side by side. Where
//! the textbook's best alignment has no such place, the library finds the same ends: nothing scores
//! more, nothing that scores as much ends before it, and the library does not overlook it.
//! [`Aligner::align_each_1_2_5`](super::Aligner::align_each_1_2_5) sees to that, and leaves the
//! others to the library's passes.
//!
//! All scores are even, so these are halves of them: 2 for a match, -3 for a mismatch, and for a
//! gap -3 and -1 for each of its bases. The shorter of the two sequences lies down the columns,
//! spread over the lanes of a register as in the library. A cell does not hold its best alignment's
//! score but what that keeps of 255: it loses what it scores less than 2 for each base down the
//! column so far, and so nothing as long as they all match. That fits into bytes however long the
//! alignment is, if it loses less than 255; one that loses more is not found.

use std::arch::x86_64::{
    __m256i, __m512i, _mm256_andnot_si256, _mm256_cmpeq_epi8, _mm256_loadu_si256, _mm256_max_epu8,
    _mm256_movemask_epi8, _mm256_set1_epi8, _mm256_set1_epi32, _mm256_setr_epi64x, _mm256_shuffle_epi8,
    _mm256_shuffle_epi32, _mm256_shufflelo_epi16, _mm256_slli_si256, _mm256_srli_epi16, _mm256_storeu_si256,
    _mm256_subs_epu8, _mm256_testz_si256, _mm512_bslli_epi128, _mm512_cmpeq_epi8_mask, _mm512_cmpgt_epu8_mask,
    _mm512_cmpneq_epi8_mask, _mm512_loadu_si512, _mm512_maskz_mov_epi8, _mm512_max_epu8, _mm512_set1_epi8,
    _mm512_set1_epi32, _mm512_setr_epi64, _mm512_shuffle_epi8, _mm512_shuffle_epi32, _mm512_shufflelo_epi16,
    _mm512_srli_epi16, _mm512_storeu_si512, _mm512_subs_epu8,
};

use super::Ends;

/// Bytes over which one sequence is spread.
const LANES: usize = 16;

/// Alignments one register holds at most.
const MOST: usize = 4;

/// What an `N` down the columns is, which equals nothing; and one along them, and the places after
/// the end of a sequence down the columns and of one along them.
const N_DOWN: i8 = 4;
const N_ALONG: u8 = 5;
const AFTER_DOWN: u8 = 6;
const AFTER_ALONG: u8 = 7;

/// What a mismatch loses, and a base down the column that is left out before or after the alignment.
const MISMATCH: u8 = 5;
const LEFT_OUT: u8 = 2;

/// What the first base of a gap loses and each further one, for bases down the column without a
/// partner and for bases along them.
const DOWN_OPENS: u8 = 6;
const DOWN_EXTENDS: u8 = 3;
const ALONG_OPENS: u8 = 4;
const ALONG_EXTENDS: u8 = 1;

/// [`LANES`] bytes for each of a few alignments. A value exists only on a CPU with its
/// instructions.
trait Bytes: Copy {
    const ALIGNMENTS: usize;

    /// The same byte everywhere.
    ///
    /// # Safety
    ///
    /// The CPU must have the type's instructions.
    unsafe fn splat(byte: u8) -> Self;

    /// `bytes`, of which there must be as many as fit.
    ///
    /// # Safety
    ///
    /// The CPU must have the type's instructions.
    unsafe fn load(bytes: &[u8]) -> Self;

    /// One byte in all lanes of each alignment.
    ///
    /// # Safety
    ///
    /// The CPU must have the type's instructions.
    unsafe fn each(bytes: [u8; MOST]) -> Self;

    /// This without `other`, down to 0.
    fn less(self, other: Self) -> Self;
    fn max(self, other: Self) -> Self;
    /// Each alignment's bytes moved up by `BYTES`, zeros first.
    fn up<const BYTES: i32>(self) -> Self;
    /// This where `a` and `b` differ, 0 where they are equal.
    fn where_unlike(self, a: Self, b: Self) -> Self;
    /// A bit for each byte that equals `other`'s.
    fn equal(self, other: Self) -> u64;
    fn is_any_greater(self, other: Self) -> bool;
    /// The greatest byte of each alignment.
    fn greatest(self) -> [u8; MOST];
}

/// Implements [`Bytes`] for a register type, given its instructions.
macro_rules! bytes {
    (
        $name:ident($register:ty), $alignments:literal, $splat:ident, $load:ident, $store:ident, $each:expr,
        $less:ident, $max:ident, $up:ident, $where_unlike:expr, $equal:expr, $any_greater:expr,
        $swap:ident, $swap_low:ident, $shift_words:ident
    ) => {
        #[derive(Clone, Copy)]
        struct $name($register);

        // SAFETY of the blocks: a value, or the caller's promise, says that the CPU has the
        // instructions; loads and stores are unaligned and of as many bytes as the slices hold.
        impl Bytes for $name {
            const ALIGNMENTS: usize = $alignments;

            #[inline(always)]
            unsafe fn splat(byte: u8) -> Self {
                // SAFETY: as above.
                Self(unsafe { $splat(byte as i8) })
            }

            #[inline(always)]
            unsafe fn load(bytes: &[u8]) -> Self {
                assert_eq!(bytes.len(), $alignments * LANES, "a register's worth of bytes");
                // SAFETY: as above.
                Self(unsafe { $load(bytes.as_ptr().cast()) })
            }

            #[inline(always)]
            unsafe fn each(bytes: [u8; MOST]) -> Self {
                // SAFETY: as above.
                Self(unsafe { $each(i32::from_le_bytes(bytes)) })
            }

            #[inline(always)]
            fn less(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $less(self.0, other.0) })
            }

            #[inline(always)]
            fn max(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $max(self.0, other.0) })
            }

            #[inline(always)]
            fn up<const BYTES: i32>(self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $up::<BYTES>(self.0) })
            }

            #[inline(always)]
            fn where_unlike(self, a: Self, b: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $where_unlike(self.0, a.0, b.0) })
            }

            #[inline(always)]
            fn equal(self, other: Self) -> u64 {
                // SAFETY: as above.
                unsafe { $equal(self.0, other.0) }
            }

            #[inline(always)]
            fn is_any_greater(self, other: Self) -> bool {
                // SAFETY: as above.
                unsafe { $any_greater(self.0, other.0) }
            }

            #[inline(always)]
            fn greatest(self) -> [u8; MOST] {
                let mut out = [0; MOST * LANES];
                // SAFETY: as above.
                unsafe {
                    // One half of each alignment's bytes against the other, down to one byte: 0x4e
                    // swaps halves of four, 0xb1 neighbours.
                    let v = $max(self.0, $swap::<0x4e>(self.0));
                    let v = $max(v, $swap::<0xb1>(v));
                    let v = $max(v, $swap_low::<0xb1>(v));
                    $store(out.as_mut_ptr().cast(), $max(v, $shift_words::<8>(v)));
                }
                std::array::from_fn(|n| out[n * LANES])
            }
        }
    };
}

bytes!(
    Two(__m256i),
    2,
    _mm256_set1_epi8,
    _mm256_loadu_si256,
    _mm256_storeu_si256,
    |bytes| {
        let second = i64::from_le_bytes([1; 8]);
        _mm256_shuffle_epi8(_mm256_set1_epi32(bytes), _mm256_setr_epi64x(0, 0, second, second))
    },
    _mm256_subs_epu8,
    _mm256_max_epu8,
    _mm256_slli_si256,
    |value, a, b| _mm256_andnot_si256(_mm256_cmpeq_epi8(a, b), value),
    |a, b| u64::from(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a, b)) as u32),
    |a, b| {
        let more = _mm256_subs_epu8(a, b);
        _mm256_testz_si256(more, more) == 0
    },
    _mm256_shuffle_epi32,
    _mm256_shufflelo_epi16,
    _mm256_srli_epi16
);

bytes!(
    Four(__m512i),
    4,
    _mm512_set1_epi8,
    _mm512_loadu_si512,
    _mm512_storeu_si512,
    |bytes| {
        let [second, third, fourth] = [1, 2, 3].map(|n| i64::from_le_bytes([n; 8]));
        let lanes = _mm512_setr_epi64(0, 0, second, second, third, third, fourth, fourth);
        _mm512_shuffle_epi8(_mm512_set1_epi32(bytes), lanes)
    },
    _mm512_subs_epu8,
    _mm512_max_epu8,
    _mm512_bslli_epi128,
    |value, a, b| _mm512_maskz_mov_epi8(_mm512_cmpneq_epi8_mask(a, b), value),
    |a, b| _mm512_cmpeq_epi8_mask(a, b),
    |a, b| _mm512_cmpgt_epu8_mask(a, b) != 0,
    _mm512_shuffle_epi32,
    _mm512_shufflelo_epi16,
    _mm512_srli_epi16
);

/// Two sequences to align.
#[derive(Debug, Clone, Copy)]
struct Pair<'a> {
    down: &'a [i8],
    along: &'a [i8],
}

/// Which end is taken of those of alignments that score the same: the first in one sequence and, of
/// those, the first in the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum First {
    Down,
    Along,
}

/// The last pair of bases of a best alignment.
#[derive(Debug, Clone, Copy, Default)]
struct Last {
    /// What the alignment keeps of 255 in all, 0 if that is nothing.
    kept: u8,
    down: usize,
    along: usize,
    /// Whether it lies in the last column so far, so that `down` is not known yet.
    is_new: bool,
}

/// What so many bases lose that are left out.
fn left_out(bases: usize) -> u8 {
    u8::try_from(bases * usize::from(LEFT_OUT)).unwrap_or(u8::MAX)
}

/// The first base down a column where the alignment numbered `n` keeps `kept` in all.
#[inline(always)]
fn first_down<V: Bytes>(column: &[V], down: &[(V, V)], n: usize, kept: V) -> usize {
    let rows = column.len();
    let mut found = usize::MAX;
    for (row, (&cell, &(_, left_out_after))) in column.iter().zip(down).enumerate() {
        let lanes = (cell.less(left_out_after).equal(kept) >> (n * LANES)) as u16;
        if lanes != 0 {
            found = found.min(row + lanes.trailing_zeros() as usize * rows);
        }
    }
    found
}

/// Aligns as many pairs as `V` holds, or fewer.
///
/// # Safety
///
/// The CPU must have the instructions of `V`.
#[inline(always)]
unsafe fn align<V: Bytes>(pairs: &[Pair<'_>], first: First) -> [Last; MOST] {
    // SAFETY: the caller's promise.
    let splat = |byte: u8| unsafe { V::splat(byte) };
    // SAFETY: the caller's promise.
    let load = |bytes: &[u8]| unsafe { V::load(bytes) };
    // SAFETY: the caller's promise.
    let each = |bytes: [u8; MOST]| unsafe { V::each(bytes) };
    assert!(pairs.len() <= V::ALIGNMENTS, "{} alignments at once", pairs.len());
    let rows = pairs.iter().map(|pair| pair.down.len()).max().unwrap_or(0).div_ceil(LANES);
    let columns = pairs.iter().map(|pair| pair.along.len()).max().unwrap_or(0);
    let mut lasts = [Last::default(); MOST];
    if rows == 0 {
        return lasts;
    }

    // By row, the bases as they lie in the lanes, and what is lost by those after each.
    let width = V::ALIGNMENTS * LANES;
    let (mut bases, mut after) = (vec![AFTER_DOWN; rows * width], vec![0; rows * width]);
    for (n, pair) in pairs.iter().enumerate() {
        for (lane, part) in pair.down.chunks(rows).enumerate() {
            let left = pair.down.len() - lane * rows;
            for (row, &base) in part.iter().enumerate() {
                let at = row * width + n * LANES + lane;
                bases[at] = base as u8;
                after[at] = left_out(left - row - 1);
            }
        }
    }
    let down: Vec<(V, V)> = bases
        .chunks_exact(width)
        .zip(after.chunks_exact(width))
        .map(|(bases, after)| (load(bases), load(after)))
        .collect();
    // What is kept where an alignment starts: in the first row, by lane.
    let mut starts = [0; MOST * LANES];
    for (i, start) in starts.iter_mut().enumerate() {
        *start = u8::MAX - left_out(i % LANES * rows);
    }
    let starts = load(&starts[..width]);
    let mut along = vec![[AFTER_ALONG; MOST]; columns];
    for (n, pair) in pairs.iter().enumerate() {
        for (bases, &base) in along.iter_mut().zip(pair.along) {
            bases[n] = if base == N_DOWN { N_ALONG } else { base as u8 };
        }
    }

    let zero = splat(0);
    let (mismatch, next) = (splat(MISMATCH), splat(LEFT_OUT));
    let (down_opens, down_extends) = (splat(DOWN_OPENS), splat(DOWN_EXTENDS));
    let (along_opens, along_extends) = (splat(ALONG_OPENS), splat(ALONG_EXTENDS));
    // What a gap down the column loses over one lane, two, four, and eight.
    let [over_one, over_two, over_four, over_eight] =
        [1, 2, 4, 8].map(|lanes| splat(u8::try_from(lanes * rows * usize::from(DOWN_EXTENDS)).unwrap_or(u8::MAX)));
    let (mut cells, mut before, mut gaps) = (vec![zero; rows], vec![zero; rows], vec![zero; rows]);
    for (column, &bases) in along.iter().enumerate() {
        let bases = each(bases);
        std::mem::swap(&mut cells, &mut before);
        let mut across = before[rows - 1].up::<1>();
        let (mut gap_down, mut highest, mut start) = (zero, zero, starts);
        for (((cell, gap), &beside), &(base, after)) in cells.iter_mut().zip(&mut gaps).zip(&before).zip(&down) {
            *gap = gap.less(along_extends).max(beside.less(along_opens));
            let paired = across.max(start).less(mismatch.where_unlike(base, bases));
            let kept = paired.max(*gap).max(gap_down);
            *cell = kept;
            highest = highest.max(paired.less(after));
            gap_down = gap_down.less(down_extends).max(kept.less(down_opens));
            start = start.less(next);
            across = beside;
        }

        // How the gaps that leave a lane enter the next, and those after it.
        let mut gap = gap_down.up::<1>();
        gap = gap.max(gap.less(over_one).up::<1>());
        gap = gap.max(gap.less(over_two).up::<2>());
        gap = gap.max(gap.less(over_four).up::<4>());
        gap = gap.max(gap.less(over_eight).up::<8>());
        for cell in &mut cells {
            *cell = cell.max(gap);
            gap = gap.less(down_extends);
            // From here on no gap is better than what was there.
            if !gap.is_any_greater(cell.less(down_opens)) {
                break;
            }
        }

        // An alignment that ends in a gap is never the best.
        for (n, (last, kept)) in lasts.iter_mut().zip(highest.greatest()).enumerate().take(pairs.len()) {
            if kept > last.kept {
                *last = Last { kept, along: column, is_new: true, down: 0 };
                continue;
            }
            if last.is_new {
                last.down = first_down(&before, &down, n, splat(last.kept));
                last.is_new = false;
            }
            if first == First::Down && kept == last.kept && kept > 0 {
                let down = first_down(&cells, &down, n, splat(kept));
                if down < last.down {
                    (last.down, last.along) = (down, column);
                }
            }
        }
    }
    for (n, last) in lasts.iter_mut().enumerate().filter(|(_, last)| last.is_new) {
        last.down = first_down(&cells, &down, n, splat(last.kept));
    }
    lasts
}

#[target_feature(enable = "avx512f,avx512bw")]
fn align_four(pairs: &[Pair<'_>], first: First) -> [Last; MOST] {
    // SAFETY: this function has the instructions.
    unsafe { align::<Four>(pairs, first) }
}

#[target_feature(enable = "avx2")]
fn align_two(pairs: &[Pair<'_>], first: First) -> [Last; MOST] {
    // SAFETY: this function has the instructions.
    unsafe { align::<Two>(pairs, first) }
}

/// Half the score of a best alignment, 0 or less where nothing aligns, and its last bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct End {
    half: i32,
    read: usize,
    reference: usize,
}

/// The end of the best alignment of each read and reference: of those that score the same, the first
/// in the reference and then in the read. `None` where it loses too much.
fn each_end(pairs: &[(&[i8], &[i8])]) -> Vec<Option<End>> {
    type Kernel = unsafe fn(&[Pair<'_>], First) -> [Last; MOST];
    let (kernel, together): (Kernel, usize) = if is_x86_feature_detected!("avx512bw") {
        (align_four, Four::ALIGNMENTS)
    } else if is_x86_feature_detected!("avx2") {
        (align_two, Two::ALIGNMENTS)
    } else {
        return vec![None; pairs.len()];
    };
    let mut ends = vec![None; pairs.len()];
    // The shorter sequence lies down the columns, and pairs of like length go together.
    let (reads_down, references_down): (Vec<usize>, Vec<usize>) =
        (0..pairs.len()).partition(|&i| pairs[i].0.len() <= pairs[i].1.len());
    for (mut order, first) in [(reads_down, First::Along), (references_down, First::Down)] {
        order.sort_by_key(|&i| pairs[i].0.len());
        for some in order.chunks(together) {
            let those: Vec<Pair<'_>> = some
                .iter()
                .map(|&i| match (first, pairs[i]) {
                    (First::Along, (down, along)) | (First::Down, (along, down)) => Pair { down, along },
                })
                .collect();
            // SAFETY: the kernel's instructions were just looked for.
            let lasts = unsafe { kernel(&those, first) };
            for ((&i, pair), last) in some.iter().zip(&those).zip(lasts).filter(|(_, last)| last.kept > 0) {
                let half = 2 * pair.down.len() as i32 - i32::from(u8::MAX - last.kept);
                let (read, reference) = match first {
                    First::Along => (last.down, last.along),
                    First::Down => (last.along, last.down),
                };
                ends[i] = Some(End { half, read, reference });
            }
        }
    }
    ends
}

/// The last bases of `sequence[..=last]`, backwards: as many as an alignment with half the score
/// `half` can reach over that has `others` bases of the other sequence.
fn backwards(sequence: &[i8], last: usize, others: usize, half: usize) -> Vec<i8> {
    // Each base has a partner or lies in a gap, which loses 1 for each of its bases, and 3.
    let most = others + (2 * others).saturating_sub(half + 3);
    sequence[..=last].iter().rev().take(most).copied().collect()
}

/// The ends of the best alignment of each of `reads`, or `None` where it loses too much, scores more
/// than the library can count, or the CPU is too old. Where nothing aligns, the score is 0.
pub(super) fn find_each(reads: &[Vec<i8>], reference: &[i8]) -> Vec<Option<Ends>> {
    let pairs: Vec<(&[i8], &[i8])> = reads.iter().map(|read| (read.as_slice(), reference)).collect();
    let lasts = each_end(&pairs);
    // The beginning: the end of the best alignment of what comes before, backwards.
    let before: Vec<(Vec<i8>, Vec<i8>)> = pairs
        .iter()
        .zip(&lasts)
        .map(|(&(read, reference), last)| {
            let Some(last) = last.filter(|last| last.half > 0) else { return Default::default() };
            let half = last.half as usize;
            (
                backwards(read, last.read, last.reference + 1, half),
                backwards(reference, last.reference, last.read + 1, half),
            )
        })
        .collect();
    let before: Vec<(&[i8], &[i8])> = before.iter().map(|(read, reference)| (&read[..], &reference[..])).collect();
    let ends = lasts.iter().zip(each_end(&before)).map(|(last, first)| {
        let last = (*last)?;
        let score = (2 * last.half.max(0)).try_into().ok().filter(|&score: &u16| score < i16::MAX as u16)?;
        if score == 0 {
            return Some(Ends { score, ..Ends::default() });
        }
        let first = first.filter(|first| first.half == last.half)?;
        Some(Ends {
            score,
            backward_score: score,
            ref_begin: (last.reference - first.reference) as i32,
            ref_end: last.reference as i32,
            read_begin: (last.read - first.read) as i32,
            read_end: last.read as i32,
            is_textbook: true,
        })
    });
    ends.collect()
}

#[cfg(test)]
mod tests {
    use super::super::random::Random;
    use super::super::{GAP_EXTEND, GAP_OPEN, MATCH, N, score_matrix};
    use super::*;

    /// The textbook's dynamic programme, cell by cell.
    fn by_the_textbook(read: &[i8], reference: &[i8]) -> End {
        let (open, extend) = (i32::from(GAP_OPEN), i32::from(GAP_EXTEND));
        let matrix = score_matrix();
        let mut best = (0, 0, 0);
        let (mut scores, mut deletions) = (vec![0; read.len()], vec![0; read.len()]);
        for (column, &other) in reference.iter().enumerate() {
            let (mut across, mut above, mut insertion) = (0, 0, 0);
            for (row, &base) in read.iter().enumerate() {
                let beside = scores[row];
                deletions[row] = (deletions[row] - extend).max(beside - open);
                insertion = (insertion - extend).max(above - open);
                let paired = across + i32::from(matrix[other as usize * N + base as usize]);
                above = paired.max(deletions[row]).max(insertion).max(0);
                scores[row] = above;
                across = beside;
                if above > best.0 {
                    best = (above, row, column);
                }
            }
        }
        End { half: best.0 / 2, read: best.1, reference: best.2 }
    }

    /// Both widths against the textbook, for pairs of unlike lengths at once and either sequence
    /// down the columns.
    #[test]
    fn kernels_follow_the_textbook() {
        let mut random = Random::new(0x2b99_2ddf_a232_49d6);
        let (mut found, mut lost) = (0, 0);
        for _ in 0..2000 {
            let most = if random.below(20) == 0 { 2000 } else { 300 };
            let reference = random.reference(most);
            let reads: Vec<Vec<i8>> = (0..1 + random.below(MOST)).map(|_| random.read(&reference)).collect();
            let wanted: Vec<End> = reads.iter().map(|read| by_the_textbook(read, &reference)).collect();
            for first in [First::Down, First::Along] {
                let pairs: Vec<Pair<'_>> = reads
                    .iter()
                    .map(|read| match first {
                        First::Down => Pair { down: &reference, along: read },
                        First::Along => Pair { down: read, along: &reference },
                    })
                    .collect();
                let mut runs = Vec::new();
                if is_x86_feature_detected!("avx2") {
                    // SAFETY: the CPU was just asked.
                    runs.push(
                        pairs
                            .chunks(2)
                            .flat_map(|some| unsafe { align_two(some, first) }[..some.len()].to_vec())
                            .collect::<Vec<Last>>(),
                    );
                }
                if is_x86_feature_detected!("avx512bw") {
                    // SAFETY: the CPU was just asked.
                    runs.push(unsafe { align_four(&pairs, first) }[..pairs.len()].to_vec());
                }
                for ((last, pair), want) in runs.iter().flat_map(|run| run.iter().zip(&pairs).zip(&wanted)) {
                    let all = i32::from(MATCH) / 2 * pair.down.len() as i32;
                    if all - want.half >= 255 {
                        assert_eq!(last.kept, 0, "{pair:?} {want:?}");
                        lost += 1;
                        continue;
                    }
                    let half = all - i32::from(255 - last.kept);
                    if want.half == 0 {
                        assert!(half <= 0, "{pair:?} {last:?}");
                        continue;
                    }
                    let (read, reference) = match first {
                        First::Down => (last.along, last.down),
                        First::Along => (last.down, last.along),
                    };
                    assert_eq!(End { half, read, reference }, *want, "{first:?} {pair:?}");
                    found += 1;
                }
            }
        }
        // Each width the CPU has goes over the same pairs.
        let widths = i32::from(is_x86_feature_detected!("avx2")) + i32::from(is_x86_feature_detected!("avx512bw"));
        assert!(
            found > 5_000 * widths && lost > 100 * widths || widths == 0,
            "found {found}, lost {lost} with {widths} widths"
        );
    }

    /// What is before an alignment is cut to what it can reach over, and it begins where the
    /// library's backward pass over all of it says.
    #[test]
    fn beginnings_are_those_of_the_library() {
        let mut random = Random::new(0x6a09_e667_f3bc_c908);
        let (mut same, mut others) = (0, 0);
        for _ in 0..1000 {
            let reference = random.reference(400);
            let reads: Vec<Vec<i8>> = (0..5).map(|_| random.read(&reference)).collect();
            let library = Ends::find_each(&reads, &reference, &score_matrix());
            for ((read, ends), library) in reads.iter().zip(find_each(&reads, &reference)).zip(library) {
                let Some(ends) = ends else { continue };
                assert!(ends.score >= library.score, "{reference:?} {read:?}");
                // Where the library overlooks nothing, all is the same.
                if (ends.score, ends.ref_end, ends.read_end) != (library.score, library.ref_end, library.read_end)
                    || library.backward_score < library.score
                    || ends.score == 0
                {
                    others += 1;
                    continue;
                }
                assert_eq!(
                    (ends.ref_begin, ends.read_begin),
                    (library.ref_begin, library.read_begin),
                    "{reference:?} {read:?}"
                );
                same += 1;
            }
        }
        assert!(same > 3000 || !is_x86_feature_detected!("avx2"), "same {same}, others {others}");
    }
}

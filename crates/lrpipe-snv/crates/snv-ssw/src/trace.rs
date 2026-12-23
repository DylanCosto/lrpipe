//! The traceback of release 1.2.5 (`banded_sw`), for less work: the same directions, but worked out
//! many at a time, along the diagonals on which cells do not depend on each other, and only before
//! the bases that both sequences end with.

use super::{GAP_EXTEND, GAP_OPEN, MATCH, MISMATCH};

const OPEN: i16 = GAP_OPEN as i16;
const EXTEND: i16 = GAP_EXTEND as i16;
const SAME: i16 = MATCH as i16;
const DIFFERENT: i16 = -(MISMATCH as i16);

/// Cells worked out at a time.
const LANES: usize = 16;

/// What a cell's best alignment ends with: two bases side by side if neither of these.
const GAP: u8 = 1;
/// The gap is an insertion.
const INSERTION: u8 = 2;
/// The insertion that could end here starts here.
const INSERTION_OPENS: u8 = 4;
/// The deletion that could end here starts here.
const DELETION_OPENS: u8 = 8;
/// Nothing aligned ends here.
const NOTHING: u8 = 16;

/// The cells within `width` of the main diagonal, as `banded_sw` fills them in.
#[derive(Debug, Default)]
struct Band {
    /// Bases of the read, and of the reference.
    rows: usize,
    columns: usize,
    width: usize,
    /// By the sum of row and column, then by row, `stride` each.
    cells: Vec<u8>,
    stride: usize,
    /// The score of the last cell.
    last: i16,
    /// The best score of any.
    best: i16,
}

/// Scores along one diagonal, by row: that of row `i` is at `i + 1`.
type Scores = Vec<i16>;

type Lanes = [i16; LANES];

/// `LANES` values from `at` on.
#[inline(always)]
fn lanes(values: &[i16], at: usize) -> Lanes {
    *values[at..].first_chunk().expect("room for whole lanes")
}

/// `mark` where `a` is greater than `b`.
#[inline(always)]
fn greater(a: &Lanes, b: &Lanes, mark: u8) -> Lanes {
    std::array::from_fn(|k| if a[k] > b[k] { i16::from(mark) } else { 0 })
}

impl Band {
    /// The first row on the diagonal of cells whose row and column add up to `sum`.
    fn first_row(&self, sum: usize) -> usize {
        sum.saturating_sub(self.width).div_ceil(2).max((sum + 1).saturating_sub(self.columns))
    }

    /// Fills in the band for all of both sequences. `ref_len` is how long the reference is to
    /// `banded_sw`, which it may be cut from.
    fn fill(&mut self, reference: &[i8], read: &[i8], width: usize, ref_len: usize) {
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            #[target_feature(enable = "avx2")]
            fn with_avx2(band: &mut Band, reference: &[i8], read: &[i8], width: usize, ref_len: usize) {
                band.fill_in(reference, read, width, ref_len);
            }
            // SAFETY: the CPU has AVX2.
            unsafe { with_avx2(self, reference, read, width, ref_len) };
            return;
        }
        self.fill_in(reference, read, width, ref_len);
    }

    #[inline(always)]
    fn fill_in(&mut self, reference: &[i8], read: &[i8], width: usize, ref_len: usize) {
        (self.rows, self.columns, self.width) = (read.len(), reference.len(), width);
        self.stride = (width + 1).next_multiple_of(LANES);
        let sums = self.rows + self.columns - 1;
        self.cells.clear();
        self.cells.resize(sums * self.stride, 0);
        self.best = 0;
        // `N` equals nothing, itself included. On a diagonal, the reference goes backwards.
        let read: Vec<i16> = read.iter().map(|&b| i16::from(b)).chain([-1; LANES]).collect();
        let base = |&b: &i8| if b < 4 { i16::from(b) } else { -2 };
        let backwards: Vec<i16> = reference.iter().rev().map(base).chain([-2; LANES]).collect();
        let blank: Scores = vec![0; self.rows + 2 + LANES];
        // The scores on this diagonal, the last, and the one before; those of insertions; those of
        // deletions, for which one is enough.
        let (mut h, mut h1, mut h2) = (blank.clone(), blank.clone(), blank.clone());
        let (mut e, mut e1, mut f) = (blank.clone(), blank.clone(), blank);
        for (sum, cells) in self.cells.chunks_exact_mut(self.stride).enumerate() {
            let first = sum.saturating_sub(width).div_ceil(2).max((sum + 1).saturating_sub(self.columns));
            let last = ((sum + width) / 2).min(self.rows - 1).min(sum);
            let shift = self.columns - 1 - (sum - first);
            for (n, cells) in cells.as_chunks_mut::<LANES>().0.iter_mut().take((last - first) / LANES + 1).enumerate() {
                let at = first + n * LANES;
                // One step at a time over all lanes, which the compiler makes vectors of.
                let (above, before, across) = (lanes(&h1, at), lanes(&h1, at + 1), lanes(&h2, at));
                let opened_e = above.map(|h| h - OPEN);
                let extended_e = lanes(&e1, at).map(|e| e - EXTEND);
                let opened_f = before.map(|h| h - OPEN);
                let extended_f = lanes(&f, at + 1).map(|f| f - EXTEND);
                let new_e: Lanes = std::array::from_fn(|k| opened_e[k].max(extended_e[k]));
                let new_f: Lanes = std::array::from_fn(|k| opened_f[k].max(extended_f[k]));
                let some_f = new_f.map(|f| f.max(0));
                let gap: Lanes = std::array::from_fn(|k| new_e[k].max(some_f[k]));
                let (bases, others) = (lanes(&read, at), lanes(&backwards, shift + n * LANES));
                let score: Lanes = std::array::from_fn(|k| if bases[k] == others[k] { SAME } else { DIFFERENT });
                let side_by_side: Lanes = std::array::from_fn(|k| across[k] + score[k]);
                let new_h: Lanes = std::array::from_fn(|k| gap[k].max(side_by_side[k]));
                let marks = [
                    greater(&gap, &side_by_side, GAP),
                    greater(&new_e, &some_f, INSERTION),
                    greater(&opened_e, &extended_e, INSERTION_OPENS),
                    greater(&opened_f, &extended_f, DELETION_OPENS),
                    greater(&[1; LANES], &new_h, NOTHING),
                ];
                *cells = std::array::from_fn(|k| marks.iter().fold(0, |all, mark| all | mark[k]) as u8);
                h[at + 1..][..LANES].copy_from_slice(&new_h);
                e[at + 1..][..LANES].copy_from_slice(&new_e);
                f[at + 1..][..LANES].copy_from_slice(&new_f);
            }
            for &score in &h[first + 1..last + 2] {
                self.best = self.best.max(score);
            }
            self.last = h[last + 1];
            // Outside the band, scores are 0.
            for scores in [&mut h, &mut e, &mut f] {
                (scores[first], scores[last + 2]) = (0, 0);
            }
            // Where the band is wide for the reference, the original forgets the scores of its last
            // base in some rows.
            let is_forgotten = self.columns == ref_len
                && sum + 1 - first == ref_len
                && ref_len < 2 * width + 2
                && first <= width
                && ref_len <= first + 1 + width;
            if is_forgotten {
                (h[first + 1], e[first + 1]) = (0, 0);
            }
            std::mem::swap(&mut h2, &mut h1);
            std::mem::swap(&mut h1, &mut h);
            std::mem::swap(&mut e1, &mut e);
        }
    }

    /// Goes back from the last cell, `same` bases before the ends of both sequences, or returns
    /// `None` where it gets off the alignment.
    fn trace(&self, same: usize) -> Option<Vec<(u8, u32)>> {
        let (mut i, mut j) = (self.rows, self.columns - 1);
        let mut ops: Vec<(u8, u32)> = vec![(b'M', same as u32)];
        // The gap it is within.
        let mut within = None;
        while i > 0 && j > 0 {
            let row = i - 1;
            if row.abs_diff(j) > self.width {
                return None;
            }
            let cell = self.cells[(row + j) * self.stride + row - self.first_row(row + j)];
            if within.is_none() {
                if cell & NOTHING != 0 {
                    return None;
                }
                within = (cell & GAP != 0).then_some(cell & INSERTION != 0);
            }
            let op = match within {
                Some(true) => {
                    i -= 1;
                    within = within.filter(|_| cell & INSERTION_OPENS == 0);
                    b'I'
                }
                Some(false) => {
                    j -= 1;
                    within = within.filter(|_| cell & DELETION_OPENS == 0);
                    b'D'
                }
                None => {
                    (i, j) = (i - 1, j - 1);
                    b'M'
                }
            };
            match ops.last_mut() {
                Some(last) if last.0 == op => last.1 += 1,
                _ => ops.push((op, 1)),
            }
        }
        match ops.last_mut() {
            Some(last) if last.0 == b'M' => last.1 += 1,
            _ => ops.push((b'M', 1)),
        }
        ops.reverse();
        Some(ops)
    }
}

/// The operations of the best alignment of all of both sequences, whose score the first passes
/// found, or `None` where only `banded_sw` can tell what it gives.
pub(super) fn trace(reference: &[i8], read: &[i8], score: i32) -> Option<Vec<(u8, u32)>> {
    let (shorter, longer) = (reference.len().min(read.len()), reference.len().max(read.len()));
    let gap = longer - shorter;
    // Bases both end with are side by side in what `banded_sw` finds, whatever comes before.
    let ends = reference.iter().rev().zip(read.iter().rev());
    let same = ends.take_while(|&(a, b)| a == b && *a < 4).count();
    let all = i32::from(MATCH) * shorter as i32;
    if all > i32::from(i16::MAX) {
        return None;
    }
    // All bases of the shorter and one gap, as far left as it goes. An insertion beside a deletion,
    // which the first passes can overlook, would score no more than this.
    if (1..=7).contains(&gap)
        && score == all - i32::from(OPEN) - i32::from(EXTEND) * (gap as i32 - 1)
        && (1..shorter).contains(&same)
    {
        let op = if read.len() > reference.len() { b'I' } else { b'D' };
        return Some(vec![(b'M', (shorter - same) as u32), (op, gap as u32), (b'M', same as u32)]);
    }

    let same = same.min(shorter - 1);
    let (cut_reference, cut_read) = (&reference[..reference.len() - same], &read[..read.len() - same]);
    let mut band = Band::default();
    let mut width = gap + 1;
    loop {
        band.fill(cut_reference, cut_read, width, reference.len());
        if i32::from(band.last) + i32::from(MATCH) * same as i32 >= score {
            return band.trace(same);
        }
        // Whether the band gets any wider depends on all of its cells.
        band.fill(reference, read, width, reference.len());
        if i32::from(band.best) >= score || 2 * width > longer {
            return band.trace(0);
        }
        width *= 2;
    }
}

#[cfg(test)]
mod tests {
    use super::super::random::Random;
    use super::super::{Ends, Release, banded_sw, score_matrix};
    use super::*;

    /// What `banded_sw` gives for the same.
    fn original(reference: &[i8], read: &[i8], score: i32) -> Option<Vec<(u8, u32)>> {
        let (ref_len, read_len) = (reference.len(), read.len());
        let width = ref_len.abs_diff(read_len) as i32 + 1;
        banded_sw(reference, read, ref_len, read_len, score, width, &score_matrix(), Release::V1_2_5)
    }

    #[test]
    fn goes_back_the_way_the_original_does() {
        let mut random = Random::new(0x0f1e_2d3c_4b5a_6978);
        let (mut traced, mut left) = (0, 0);
        for _ in 0..1500 {
            let reference = random.reference(300);
            let reads: Vec<Vec<i8>> = (0..4).map(|_| random.read(&reference)).collect();
            for (read, ends) in reads.iter().zip(Ends::find_each(&reads, &reference, &score_matrix())) {
                if ends.score == 0 || ends.score > ends.backward_score {
                    continue;
                }
                let reference = &reference[ends.ref_begin as usize..=ends.ref_end as usize];
                let read = &read[ends.read_begin as usize..=ends.read_end as usize];
                // For a score that is never reached, the band gets as wide as it can.
                for score in [i32::from(ends.score), i32::from(ends.score) + 5000] {
                    match trace(reference, read, score) {
                        Some(ops) => {
                            assert_eq!(Some(&ops), original(reference, read, score).as_ref(), "{reference:?} {read:?}");
                            traced += 1;
                        }
                        None => left += 1,
                    }
                }
            }
        }
        assert!(traced > 10_000 && left < 100, "traced {traced}, left {left} to the original");
    }
}

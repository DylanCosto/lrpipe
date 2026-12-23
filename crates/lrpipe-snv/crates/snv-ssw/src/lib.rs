//! Port of the Striped Smith-Waterman library, as `StripedSmithWaterman::Aligner` runs it: the
//! release Clair3 bundles (`preprocess/realign/ssw.c` and `ssw_cpp.cpp`, with its default scores)
//! in [`Aligner::align`], and release 1.2.5, which DeepVariant builds with (and calls with the same
//! scores), in [`Aligner::align_1_2_5`]. The library is Mengyao Zhao's, copyright Boston College,
//! under the MIT license: its notice is in `lrpipe-snv/LICENSE-SSW`.
//!
//! The striped kernels are reproduced rather than replaced by a textbook dynamic programme:
//! their lazy-F loop does not update `E` after correcting `H`, so scores and end positions
//! depend on the SSE2 lane layout. Both the 8-bit kernel (tried first) and the 16-bit one (on
//! overflow) are reproduced, with their saturating arithmetic: on x86-64 with a faster way to the
//! lazy-F loop's values (`x86`), on aarch64 with the NEON counterparts of the SSE2 instructions
//! lane for lane (`neon`), elsewhere emulated lane by lane (`lanes`), which the tests check them
//! against. Most of release 1.2.5's alignments are found in less time where that is sure to give the
//! same (`textbook`).

#[cfg(target_arch = "x86_64")]
mod textbook;
mod trace;
#[cfg(target_arch = "x86_64")]
mod x86;

/// `kBaseTranslation`: `A`/`a` 0, `C` 1, `G` 2, `T`/`U` 3, anything else 4.
fn translate(base: u8) -> i8 {
    match base {
        b'A' | b'a' | b'U' | b'u' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Alphabet size of the score matrix (`score_matrix_size_`).
const N: usize = 5;
/// `Aligner()` defaults: match 4, mismatch 6, gap open 8, gap extend 2.
const MATCH: i8 = 4;
const MISMATCH: i8 = 6;
const GAP_OPEN: u8 = 8;
const GAP_EXTEND: u8 = 2;

/// `BuildSwScoreMatrix`: `N` mismatches everything, itself included.
fn score_matrix() -> [i8; N * N] {
    let mut m = [-MISMATCH; N * N];
    for i in 0..4 {
        m[i * N + i] = MATCH;
    }
    m
}

/// The result `Aligner::Align` fills in (the fields the original reads).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Alignment {
    /// `sw_score`.
    pub score: u16,
    /// `ref_begin`, 0-based.
    pub ref_begin: i32,
    /// `ref_end`, 0-based.
    pub ref_end: i32,
    /// `query_begin`, 0-based.
    pub query_begin: i32,
    /// `query_end`, 0-based.
    pub query_end: i32,
    /// `cigar_string`, with `=` and `X` instead of `M`.
    pub cigar: String,
}

/// What release 1.2.5 finds for a query. Its aligned part's operations are `M`, `I` and `D`; the
/// bases before `query_begin` and after `query_end` are clipped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocalAlignment {
    /// `sw_score`.
    pub score: u16,
    /// `ref_begin`, 0-based.
    pub ref_begin: u32,
    /// `query_begin`, 0-based.
    pub query_begin: u32,
    /// `query_end`, 0-based: the last base aligned.
    pub query_end: u32,
    /// `cigar` without its clips, its `=` and `X` as one `M`.
    pub ops: Vec<(u8, u32)>,
}

/// An `Aligner` with a reference set (`SetReferenceSequence`).
#[derive(Debug, Clone)]
pub struct Aligner {
    reference: Vec<i8>,
    matrix: [i8; N * N],
}

impl Aligner {
    /// `Aligner()` then `SetReferenceSequence(reference)`.
    pub fn new(reference: &[u8]) -> Self {
        Self { reference: reference.iter().map(|&b| translate(b)).collect(), matrix: score_matrix() }
    }

    /// `Aligner::Align(query, Filter(), &alignment)`, or `None` where it returns false (an empty
    /// query or reference).
    pub fn align(&self, query: &[u8]) -> Option<Alignment> {
        if self.reference.is_empty() || query.is_empty() {
            return None;
        }
        let query: Vec<i8> = query.iter().map(|&b| translate(b)).collect();
        let raw = ssw_align(&query, &self.reference, &self.matrix, query.len() as i32);
        let mut alignment = Alignment {
            score: raw.score1,
            ref_begin: raw.ref_begin1,
            ref_end: raw.ref_end1,
            query_begin: raw.read_begin1,
            query_end: raw.read_end1,
            cigar: String::new(),
        };
        alignment.cigar = match_mismatch_cigar(&alignment, &raw.cigar, &self.reference, &query);
        Some(alignment)
    }

    /// Release 1.2.5's `Aligner::Align(query, Filter(), &alignment)`, or `None` where it aligns
    /// nothing or reports a failure: when the backward pass does not reach the score of the
    /// forward one, or the traceback leaves the band.
    pub fn align_1_2_5(&self, query: &[u8]) -> Option<LocalAlignment> {
        self.align_each_1_2_5(&[query]).pop().flatten()
    }

    /// [`Self::align_1_2_5`] for each of `queries`, which takes less time than one by one.
    pub fn align_each_1_2_5(&self, queries: &[&[u8]]) -> Vec<Option<LocalAlignment>> {
        let mut alignments = vec![None; queries.len()];
        if self.reference.is_empty() {
            return alignments;
        }
        let some: Vec<usize> = (0..queries.len()).filter(|&i| !queries[i].is_empty()).collect();
        let reads: Vec<Vec<i8>> =
            some.iter().map(|&i| queries[i].iter().map(|&base| translate(base)).collect()).collect();
        let (some, reads) = self.align_by_the_textbook(some, reads, &mut alignments);
        for (&i, alignment) in some.iter().zip(self.align_by_the_library(&reads)) {
            alignments[i] = alignment;
        }
        alignments
    }

    /// What release 1.2.5 finds for `reads`, by its own three passes.
    fn align_by_the_library(&self, reads: &[Vec<i8>]) -> Vec<Option<LocalAlignment>> {
        let align = |(read, ends): (&Vec<i8>, Ends)| {
            if ends.score == 0 || ends.score > ends.backward_score {
                return None;
            }
            self.between(&ends, read)
        };
        reads.iter().zip(Ends::find_each(reads, &self.reference, &self.matrix)).map(align).collect()
    }

    /// Finds for `reads` what the library does, in less time, and puts it into `alignments` at the
    /// places in `some`. Returns those that only the library's passes can tell.
    #[cfg(target_arch = "x86_64")]
    fn align_by_the_textbook(
        &self,
        some: Vec<usize>,
        reads: Vec<Vec<i8>>,
        alignments: &mut [Option<LocalAlignment>],
    ) -> (Vec<usize>, Vec<Vec<i8>>) {
        let found = textbook::find_each(&reads, &self.reference);
        let is_left = |((i, read), ends): &((usize, Vec<i8>), Option<Ends>)| {
            let Some(ends) = ends else { return true };
            if ends.score == 0 {
                return false;
            }
            let Some(alignment) = self.between(ends, read) else { return true };
            let is_seen = self.is_seen_by_the_library(&alignment, ends, read);
            if is_seen {
                alignments[*i] = Some(alignment);
            }
            !is_seen
        };
        some.into_iter().zip(reads).zip(found).filter(is_left).map(|(left, _)| left).unzip()
    }

    #[cfg(not(target_arch = "x86_64"))]
    fn align_by_the_textbook(
        &self,
        some: Vec<usize>,
        reads: Vec<Vec<i8>>,
        _alignments: &mut [Option<LocalAlignment>],
    ) -> (Vec<usize>, Vec<Vec<i8>>) {
        (some, reads)
    }

    /// The alignment between `ends`, or `None` where release 1.2.5 reports a failure.
    fn between(&self, ends: &Ends, read: &[i8]) -> Option<LocalAlignment> {
        let mut ops = ends.trace(read, &self.reference, &self.matrix, Release::V1_2_5)?;
        // A traceback that starts in a gap leaves an empty match behind it.
        ops.retain(|&(_, len)| len > 0);
        Some(LocalAlignment {
            score: ends.score,
            ref_begin: ends.ref_begin as u32,
            query_begin: ends.read_begin as u32,
            query_end: ends.read_end as u32,
            ops,
        })
    }

    /// Whether no pass of the library can overlook an alignment between `ends`, which score the most
    /// there is: its operations do score that much, and have no insertion beside a deletion.
    #[cfg(target_arch = "x86_64")]
    fn is_seen_by_the_library(&self, alignment: &LocalAlignment, ends: &Ends, read: &[i8]) -> bool {
        let (mut r, mut q) = (ends.ref_begin as usize, ends.read_begin as usize);
        let (mut score, mut was_gap) = (0, false);
        for &(op, len) in &alignment.ops {
            let len = len as usize;
            let is_gap = op != b'M';
            if is_gap && was_gap {
                return false;
            }
            was_gap = is_gap;
            if is_gap {
                score -= i32::from(GAP_OPEN) + i32::from(GAP_EXTEND) * (len as i32 - 1);
                if op == b'I' {
                    q += len
                } else {
                    r += len
                }
                continue;
            }
            let (Some(bases), Some(others)) = (read.get(q..q + len), self.reference.get(r..r + len)) else {
                return false;
            };
            let same = bases.iter().zip(others).filter(|&(a, b)| a == b && *a < 4).count();
            score += i32::from(MATCH) * same as i32 - i32::from(MISMATCH) * (len - same) as i32;
            (r, q) = (r + len, q + len);
        }
        score == i32::from(ends.score) && (r, q) == (ends.ref_end as usize + 1, ends.read_end as usize + 1)
    }
}

/// The releases whose tracebacks differ.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Release {
    /// The one Clair3 bundles.
    Bundled,
    /// 1.2.5.
    V1_2_5,
}

/// `s_align`, without the second-best fields the original never reads.
struct RawAlignment {
    score1: u16,
    ref_begin1: i32,
    ref_end1: i32,
    read_begin1: i32,
    read_end1: i32,
    /// `(op, length)` of the banded traceback, `op` one of `M`, `I`, `D`.
    cigar: Vec<(u8, u32)>,
}

/// What one pass is to find: the best alignment of `read` to the reference's first `ref_len` bases,
/// or one that scores `terminate`.
#[derive(Debug, Clone, Copy)]
struct Pass<'a> {
    read: &'a [i8],
    ref_len: usize,
    terminate: u16,
}

/// `alignment_end` (the best one).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct End {
    score: u16,
    reference: i32,
    read: i32,
}

/// The query profile of `qP_byte` (16 lanes, biased) or `qP_word` (8 lanes).
fn profile<T: Copy>(read: &[i8], matrix: &[i8; N * N], lanes: usize, value: impl Fn(Option<i8>) -> T) -> Vec<T> {
    let read_len = read.len();
    let seg_len = read_len.div_ceil(lanes);
    let mut out = Vec::with_capacity(N * seg_len * lanes);
    for nt in 0..N {
        for i in 0..seg_len {
            for seg in 0..lanes {
                let j = i + seg * seg_len;
                out.push(value(read.get(j).map(|&r| matrix[nt * N + r as usize])));
            }
        }
    }
    out
}

/// The kernels emulated lane by lane: the reference for the SSE2 and NEON ones, and the kernels
/// on targets with neither.
#[cfg(any(test, not(any(target_arch = "x86_64", target_arch = "aarch64"))))]
mod lanes {
    use super::{End, GAP_EXTEND, GAP_OPEN};

    /// Lane-wise vectors of the 8-bit kernel.
    type V8 = [u8; 16];
    /// Lane-wise vectors of the 16-bit kernel.
    type V16 = [i16; 8];

    fn adds_u8(a: V8, b: V8) -> V8 {
        std::array::from_fn(|k| a[k].saturating_add(b[k]))
    }
    fn subs_u8(a: V8, b: V8) -> V8 {
        std::array::from_fn(|k| a[k].saturating_sub(b[k]))
    }
    fn max_u8(a: V8, b: V8) -> V8 {
        std::array::from_fn(|k| a[k].max(b[k]))
    }
    /// `_mm_slli_si128(v, 1)`: every lane moves up one, lane 0 becomes 0.
    fn shift_u8(a: V8) -> V8 {
        std::array::from_fn(|k| if k == 0 { 0 } else { a[k - 1] })
    }

    fn adds_i16(a: V16, b: V16) -> V16 {
        std::array::from_fn(|k| a[k].saturating_add(b[k]))
    }
    /// `_mm_subs_epu16`: unsigned saturating subtraction on the 16-bit patterns.
    fn subs_u16(a: V16, b: V16) -> V16 {
        std::array::from_fn(|k| (a[k] as u16).saturating_sub(b[k] as u16) as i16)
    }
    fn max_i16(a: V16, b: V16) -> V16 {
        std::array::from_fn(|k| a[k].max(b[k]))
    }
    /// `_mm_slli_si128(v, 2)`.
    fn shift_i16(a: V16) -> V16 {
        std::array::from_fn(|k| if k == 0 { 0 } else { a[k - 1] })
    }

    /// `sw_sse2_byte`: forward (`reverse = false`) or backward over `reference[..ref_len]`.
    pub(super) fn sw_byte(
        reference: &[i8],
        reverse: bool,
        ref_len: i32,
        read_len: i32,
        profile: &[u8],
        terminate: u8,
        bias: u8,
    ) -> End {
        let seg_len = ((read_len + 15) / 16) as usize;
        let mut max: u8 = 0;
        let mut end_read = read_len - 1;
        let mut end_ref: i32 = -1;
        let mut store: Vec<V8> = vec![[0; 16]; seg_len];
        let mut load: Vec<V8> = vec![[0; 16]; seg_len];
        let mut pv_e: Vec<V8> = vec![[0; 16]; seg_len];
        let mut hmax: Vec<V8> = vec![[0; 16]; seg_len];
        let gap_o = [GAP_OPEN; 16];
        let gap_e = [GAP_EXTEND; 16];
        let v_bias = [bias; 16];
        let mut max_score: V8 = [0; 16];
        let mut max_mark: V8 = [0; 16];
        let (begin, end, step) = if reverse { (ref_len - 1, -1, -1) } else { (0, ref_len, 1) };
        let mut i = begin;
        while i != end {
            let mut v_f: V8 = [0; 16];
            let mut max_column: V8 = [0; 16];
            let mut v_h = shift_u8(store[seg_len - 1]);
            let base = reference[i as usize] as usize;
            let v_p = &profile[base * seg_len * 16..];
            std::mem::swap(&mut load, &mut store);
            for j in 0..seg_len {
                let p: V8 = v_p[j * 16..j * 16 + 16].try_into().expect("16 lanes");
                v_h = adds_u8(v_h, p);
                v_h = subs_u8(v_h, v_bias);
                let mut e = pv_e[j];
                v_h = max_u8(v_h, e);
                v_h = max_u8(v_h, v_f);
                max_column = max_u8(max_column, v_h);
                store[j] = v_h;
                v_h = subs_u8(v_h, gap_o);
                e = subs_u8(e, gap_e);
                e = max_u8(e, v_h);
                pv_e[j] = e;
                v_f = subs_u8(v_f, gap_e);
                v_f = max_u8(v_f, v_h);
                v_h = load[j];
            }
            // Lazy F loop.
            let mut j = 0;
            let mut v_h = store[j];
            v_f = shift_u8(v_f);
            let all_done = |v_h: V8, v_f: V8| subs_u8(v_f, subs_u8(v_h, gap_o)).iter().all(|&x| x == 0);
            while !all_done(v_h, v_f) {
                v_h = max_u8(v_h, v_f);
                max_column = max_u8(max_column, v_h);
                store[j] = v_h;
                v_f = subs_u8(v_f, gap_e);
                j += 1;
                if j >= seg_len {
                    j = 0;
                    v_f = shift_u8(v_f);
                }
                v_h = store[j];
            }
            max_score = max_u8(max_score, max_column);
            if max_mark != max_score {
                max_mark = max_score;
                let temp = *max_score.iter().max().expect("16 lanes");
                if temp > max {
                    max = temp;
                    if u32::from(max) + u32::from(bias) >= 255 {
                        break;
                    }
                    end_ref = i;
                    hmax.clone_from(&store);
                }
            }
            let column_max = *max_column.iter().max().expect("16 lanes");
            if column_max == terminate {
                break;
            }
            i += step;
        }
        for (index, &value) in hmax.iter().flatten().enumerate() {
            if value == max {
                let temp = (index / 16 + index % 16 * seg_len) as i32;
                end_read = end_read.min(temp);
            }
        }
        let score = if u32::from(max) + u32::from(bias) >= 255 { 255 } else { u16::from(max) };
        End { score, reference: end_ref, read: end_read }
    }

    /// `sw_sse2_word`.
    pub(super) fn sw_word(
        reference: &[i8],
        reverse: bool,
        ref_len: i32,
        read_len: i32,
        profile: &[i16],
        terminate: u16,
    ) -> End {
        let seg_len = ((read_len + 7) / 8) as usize;
        let mut max: u16 = 0;
        let mut end_read = read_len - 1;
        let mut end_ref: i32 = 0;
        let mut store: Vec<V16> = vec![[0; 8]; seg_len];
        let mut load: Vec<V16> = vec![[0; 8]; seg_len];
        let mut pv_e: Vec<V16> = vec![[0; 8]; seg_len];
        let mut hmax: Vec<V16> = vec![[0; 8]; seg_len];
        let gap_o = [i16::from(GAP_OPEN); 8];
        let gap_e = [i16::from(GAP_EXTEND); 8];
        let mut max_score: V16 = [0; 8];
        let mut max_mark: V16 = [0; 8];
        let (begin, end, step) = if reverse { (ref_len - 1, -1, -1) } else { (0, ref_len, 1) };
        let mut i = begin;
        while i != end {
            let mut v_f: V16 = [0; 8];
            let mut v_h = shift_i16(store[seg_len - 1]);
            let mut max_column: V16 = [0; 8];
            let base = reference[i as usize] as usize;
            let v_p = &profile[base * seg_len * 8..];
            std::mem::swap(&mut load, &mut store);
            for j in 0..seg_len {
                let p: V16 = v_p[j * 8..j * 8 + 8].try_into().expect("8 lanes");
                v_h = adds_i16(v_h, p);
                let mut e = pv_e[j];
                v_h = max_i16(v_h, e);
                v_h = max_i16(v_h, v_f);
                max_column = max_i16(max_column, v_h);
                store[j] = v_h;
                v_h = subs_u16(v_h, gap_o);
                e = subs_u16(e, gap_e);
                e = max_i16(e, v_h);
                pv_e[j] = e;
                v_f = subs_u16(v_f, gap_e);
                v_f = max_i16(v_f, v_h);
                v_h = load[j];
            }
            // Lazy F loop.
            'lazy: for _ in 0..8 {
                v_f = shift_i16(v_f);
                for slot in store.iter_mut() {
                    let mut v_h = max_i16(*slot, v_f);
                    max_column = max_i16(max_column, v_h);
                    *slot = v_h;
                    v_h = subs_u16(v_h, gap_o);
                    v_f = subs_u16(v_f, gap_e);
                    if !v_f.iter().zip(&v_h).any(|(f, h)| f > h) {
                        break 'lazy;
                    }
                }
            }
            max_score = max_i16(max_score, max_column);
            if max_mark != max_score {
                max_mark = max_score;
                let temp = *max_score.iter().max().expect("8 lanes") as u16;
                if temp > max {
                    max = temp;
                    end_ref = i;
                    hmax.clone_from(&store);
                }
            }
            let column_max = *max_column.iter().max().expect("8 lanes") as u16;
            if column_max == terminate {
                break;
            }
            i += step;
        }
        for (index, &value) in hmax.iter().flatten().enumerate() {
            if value as u16 == max {
                let temp = (index / 8 + index % 8 * seg_len) as i32;
                end_read = end_read.min(temp);
            }
        }
        End { score: max, reference: end_ref, read: end_read }
    }
}

/// `sw_sse2_byte` and `sw_sse2_word` with NEON (aarch64 always has it): each SSE2 instruction's
/// counterpart on the same 16 lanes, so the same values in the same order. `_mm_slli_si128` is
/// `vext` with a zero vector, the `movemask` tests are across-vector maxima and minima.
#[cfg(target_arch = "aarch64")]
mod neon {
    use super::{End, GAP_EXTEND, GAP_OPEN};
    use std::arch::aarch64::{
        int16x8_t, uint8x16_t, vceqq_s16, vceqq_u8, vcgtq_s16, vdupq_n_s16, vdupq_n_u8, vextq_s16, vextq_u8, vld1q_s16,
        vld1q_u8, vmaxq_s16, vmaxq_u8, vmaxvq_s16, vmaxvq_u8, vmaxvq_u16, vminvq_u8, vminvq_u16, vqaddq_s16, vqaddq_u8,
        vqsubq_u8, vqsubq_u16, vreinterpretq_s16_u16, vreinterpretq_u16_s16, vst1q_s16, vst1q_u8,
    };

    /// `_mm_slli_si128(v, 1)`: every lane moves up one, lane 0 becomes 0.
    #[target_feature(enable = "neon")]
    fn shift_u8(v: uint8x16_t) -> uint8x16_t {
        vextq_u8::<15>(vdupq_n_u8(0), v)
    }

    /// `_mm_slli_si128(v, 2)`.
    #[target_feature(enable = "neon")]
    fn shift_i16(v: int16x8_t) -> int16x8_t {
        vextq_s16::<7>(vdupq_n_s16(0), v)
    }

    /// `_mm_subs_epu16`: unsigned saturating subtraction on the 16-bit patterns.
    #[target_feature(enable = "neon")]
    fn subs_u16(a: int16x8_t, b: int16x8_t) -> int16x8_t {
        vreinterpretq_s16_u16(vqsubq_u16(vreinterpretq_u16_s16(a), vreinterpretq_u16_s16(b)))
    }

    /// Whether every lane of `a` equals `b`'s.
    #[target_feature(enable = "neon")]
    fn same_u8(a: uint8x16_t, b: uint8x16_t) -> bool {
        vminvq_u8(vceqq_u8(a, b)) == u8::MAX
    }

    #[target_feature(enable = "neon")]
    fn same_i16(a: int16x8_t, b: int16x8_t) -> bool {
        vminvq_u16(vceqq_s16(a, b)) == u16::MAX
    }

    #[target_feature(enable = "neon")]
    fn bytes(v: uint8x16_t) -> [u8; 16] {
        let mut out = [0u8; 16];
        // SAFETY: `out` holds 16 bytes.
        unsafe { vst1q_u8(out.as_mut_ptr(), v) };
        out
    }

    #[target_feature(enable = "neon")]
    fn words(v: int16x8_t) -> [i16; 8] {
        let mut out = [0i16; 8];
        // SAFETY: `out` holds 8 words.
        unsafe { vst1q_s16(out.as_mut_ptr(), v) };
        out
    }

    /// `sw_sse2_byte`: forward (`reverse = false`) or backward over `reference[..ref_len]`.
    pub(super) fn sw_byte(
        reference: &[i8],
        reverse: bool,
        ref_len: i32,
        read_len: i32,
        profile: &[u8],
        terminate: u8,
        bias: u8,
    ) -> End {
        // SAFETY: aarch64 always has NEON.
        unsafe { byte_kernel(reference, reverse, ref_len, read_len, profile, terminate, bias) }
    }

    #[target_feature(enable = "neon")]
    fn byte_kernel(
        reference: &[i8],
        reverse: bool,
        ref_len: i32,
        read_len: i32,
        profile: &[u8],
        terminate: u8,
        bias: u8,
    ) -> End {
        let seg_len = ((read_len + 15) / 16) as usize;
        // SAFETY: each chunk holds 16 bytes.
        let profile: Vec<uint8x16_t> =
            profile.as_chunks::<16>().0.iter().map(|c| unsafe { vld1q_u8(c.as_ptr()) }).collect();
        let zero = vdupq_n_u8(0);
        let mut max: u8 = 0;
        let mut end_read = read_len - 1;
        let mut end_ref: i32 = -1;
        let mut store = vec![zero; seg_len];
        let mut load = vec![zero; seg_len];
        let mut pv_e = vec![zero; seg_len];
        let mut hmax = vec![zero; seg_len];
        let gap_o = vdupq_n_u8(GAP_OPEN);
        let gap_e = vdupq_n_u8(GAP_EXTEND);
        let v_bias = vdupq_n_u8(bias);
        let mut max_score = zero;
        let mut max_mark = zero;
        let (begin, end, step) = if reverse { (ref_len - 1, -1, -1) } else { (0, ref_len, 1) };
        let mut i = begin;
        while i != end {
            let mut v_f = zero;
            let mut max_column = zero;
            let mut v_h = shift_u8(store[seg_len - 1]);
            let base = reference[i as usize] as usize;
            let v_p = &profile[base * seg_len..(base + 1) * seg_len];
            std::mem::swap(&mut load, &mut store);
            for j in 0..seg_len {
                v_h = vqaddq_u8(v_h, v_p[j]);
                v_h = vqsubq_u8(v_h, v_bias);
                let mut e = pv_e[j];
                v_h = vmaxq_u8(v_h, e);
                v_h = vmaxq_u8(v_h, v_f);
                max_column = vmaxq_u8(max_column, v_h);
                store[j] = v_h;
                v_h = vqsubq_u8(v_h, gap_o);
                e = vqsubq_u8(e, gap_e);
                e = vmaxq_u8(e, v_h);
                pv_e[j] = e;
                v_f = vqsubq_u8(v_f, gap_e);
                v_f = vmaxq_u8(v_f, v_h);
                v_h = load[j];
            }
            // Lazy F loop.
            let mut j = 0;
            let mut v_h = store[j];
            v_f = shift_u8(v_f);
            let all_done = |v_h: uint8x16_t, v_f: uint8x16_t| vmaxvq_u8(vqsubq_u8(v_f, vqsubq_u8(v_h, gap_o))) == 0;
            while !all_done(v_h, v_f) {
                v_h = vmaxq_u8(v_h, v_f);
                max_column = vmaxq_u8(max_column, v_h);
                store[j] = v_h;
                v_f = vqsubq_u8(v_f, gap_e);
                j += 1;
                if j >= seg_len {
                    j = 0;
                    v_f = shift_u8(v_f);
                }
                v_h = store[j];
            }
            max_score = vmaxq_u8(max_score, max_column);
            if !same_u8(max_mark, max_score) {
                max_mark = max_score;
                let temp = vmaxvq_u8(max_score);
                if temp > max {
                    max = temp;
                    if u32::from(max) + u32::from(bias) >= 255 {
                        break;
                    }
                    end_ref = i;
                    hmax.copy_from_slice(&store);
                }
            }
            if vmaxvq_u8(max_column) == terminate {
                break;
            }
            i += step;
        }
        for (index, value) in hmax.iter().flat_map(|&v| bytes(v)).enumerate() {
            if value == max {
                let temp = (index / 16 + index % 16 * seg_len) as i32;
                end_read = end_read.min(temp);
            }
        }
        let score = if u32::from(max) + u32::from(bias) >= 255 { 255 } else { u16::from(max) };
        End { score, reference: end_ref, read: end_read }
    }

    /// `sw_sse2_word`.
    pub(super) fn sw_word(
        reference: &[i8],
        reverse: bool,
        ref_len: i32,
        read_len: i32,
        profile: &[i16],
        terminate: u16,
    ) -> End {
        // SAFETY: aarch64 always has NEON.
        unsafe { word_kernel(reference, reverse, ref_len, read_len, profile, terminate) }
    }

    #[target_feature(enable = "neon")]
    fn word_kernel(
        reference: &[i8],
        reverse: bool,
        ref_len: i32,
        read_len: i32,
        profile: &[i16],
        terminate: u16,
    ) -> End {
        let seg_len = ((read_len + 7) / 8) as usize;
        // SAFETY: each chunk holds 8 words.
        let profile: Vec<int16x8_t> =
            profile.as_chunks::<8>().0.iter().map(|c| unsafe { vld1q_s16(c.as_ptr()) }).collect();
        let zero = vdupq_n_s16(0);
        let mut max: u16 = 0;
        let mut end_read = read_len - 1;
        let mut end_ref: i32 = 0;
        let mut store = vec![zero; seg_len];
        let mut load = vec![zero; seg_len];
        let mut pv_e = vec![zero; seg_len];
        let mut hmax = vec![zero; seg_len];
        let gap_o = vdupq_n_s16(i16::from(GAP_OPEN));
        let gap_e = vdupq_n_s16(i16::from(GAP_EXTEND));
        let mut max_score = zero;
        let mut max_mark = zero;
        let (begin, end, step) = if reverse { (ref_len - 1, -1, -1) } else { (0, ref_len, 1) };
        let mut i = begin;
        while i != end {
            let mut v_f = zero;
            let mut v_h = shift_i16(store[seg_len - 1]);
            let mut max_column = zero;
            let base = reference[i as usize] as usize;
            let v_p = &profile[base * seg_len..(base + 1) * seg_len];
            std::mem::swap(&mut load, &mut store);
            for j in 0..seg_len {
                v_h = vqaddq_s16(v_h, v_p[j]);
                let mut e = pv_e[j];
                v_h = vmaxq_s16(v_h, e);
                v_h = vmaxq_s16(v_h, v_f);
                max_column = vmaxq_s16(max_column, v_h);
                store[j] = v_h;
                v_h = subs_u16(v_h, gap_o);
                e = subs_u16(e, gap_e);
                e = vmaxq_s16(e, v_h);
                pv_e[j] = e;
                v_f = subs_u16(v_f, gap_e);
                v_f = vmaxq_s16(v_f, v_h);
                v_h = load[j];
            }
            // Lazy F loop.
            'lazy: for _ in 0..8 {
                v_f = shift_i16(v_f);
                for slot in store.iter_mut() {
                    let mut v_h = vmaxq_s16(*slot, v_f);
                    max_column = vmaxq_s16(max_column, v_h);
                    *slot = v_h;
                    v_h = subs_u16(v_h, gap_o);
                    v_f = subs_u16(v_f, gap_e);
                    if vmaxvq_u16(vcgtq_s16(v_f, v_h)) == 0 {
                        break 'lazy;
                    }
                }
            }
            max_score = vmaxq_s16(max_score, max_column);
            if !same_i16(max_mark, max_score) {
                max_mark = max_score;
                let temp = vmaxvq_s16(max_score) as u16;
                if temp > max {
                    max = temp;
                    end_ref = i;
                    hmax.copy_from_slice(&store);
                }
            }
            if vmaxvq_s16(max_column) as u16 == terminate {
                break;
            }
            i += step;
        }
        for (index, value) in hmax.iter().flat_map(|&v| words(v)).enumerate() {
            if value as u16 == max {
                let temp = (index / 8 + index % 8 * seg_len) as i32;
                end_read = end_read.min(temp);
            }
        }
        End { score: max, reference: end_ref, read: end_read }
    }
}

#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
use lanes::{sw_byte, sw_word};
#[cfg(target_arch = "aarch64")]
use neon::{sw_byte, sw_word};
#[cfg(target_arch = "x86_64")]
use x86::{sw_byte, sw_words};

/// The 16-bit pass for each of `passes`, all in one direction.
#[cfg(not(target_arch = "x86_64"))]
fn sw_words(reference: &[i8], reverse: bool, passes: &[Pass<'_>]) -> Vec<End> {
    let pass = |pass: &Pass<'_>| {
        let profile = profile(pass.read, &score_matrix(), 8, |v| v.map_or(0, i16::from));
        sw_word(reference, reverse, pass.ref_len as i32, pass.read.len() as i32, &profile, pass.terminate)
    };
    passes.iter().map(pass).collect()
}

/// Whether the 8-bit pass is sure to overflow: the sequences have so much in common side by side,
/// counted from where both start or from where both end.
fn is_too_much_for_bytes(read: &[i8], reference: &[i8], matrix: &[i8; N * N], bias: u8) -> bool {
    fn reaches(mut scores: impl Iterator<Item = i8>, much: i32) -> bool {
        let mut score = 0;
        scores.any(|s| {
            score = (score + i32::from(s)).max(0);
            score >= much
        })
    }
    let much = 255 - i32::from(bias);
    let score = |(&a, &b): (&i8, &i8)| matrix[a as usize * N + b as usize];
    reaches(read.iter().zip(reference).map(score), much)
        || reaches(read.iter().rev().zip(reference.iter().rev()).map(score), much)
}

/// Where the best alignment starts and ends, and its score on the way there and back.
#[derive(Debug, Clone, Copy, Default)]
struct Ends {
    score: u16,
    backward_score: u16,
    ref_begin: i32,
    ref_end: i32,
    read_begin: i32,
    read_end: i32,
    /// Whether they are the textbook's: no alignment that ends there scores as much and starts later.
    is_textbook: bool,
}

impl Ends {
    /// The first two passes of `ssw_align` for each of `reads`: the best score and where it ends,
    /// then, over the reversed read prefix, where it begins.
    fn find_each(reads: &[Vec<i8>], reference: &[i8], matrix: &[i8; N * N]) -> Vec<Self> {
        let bias = matrix.iter().map(|&v| v.min(0)).min().unwrap_or(0).unsigned_abs();
        let byte_pass = |read: &[i8], reverse: bool, ref_len: i32, terminate: u8| {
            let profile = profile(read, matrix, 16, |v| v.map_or(bias, |s| (i16::from(s) + i16::from(bias)) as u8));
            sw_byte(reference, reverse, ref_len, read.len() as i32, &profile, terminate, bias)
        };
        // Those the 8-bit pass overflows on, for which it returns 255, take the 16-bit one.
        let mut lasts: Vec<Option<End>> = reads
            .iter()
            .map(|read| {
                (!is_too_much_for_bytes(read, reference, matrix, bias))
                    .then(|| byte_pass(read, false, reference.len() as i32, u8::MAX))
                    .filter(|end| end.score != 255)
            })
            .collect();
        let wide: Vec<usize> = (0..reads.len()).filter(|&i| lasts[i].is_none()).collect();
        let passes: Vec<Pass<'_>> =
            wide.iter().map(|&i| Pass { read: &reads[i], ref_len: reference.len(), terminate: u16::MAX }).collect();
        for (&i, end) in wide.iter().zip(sw_words(reference, false, &passes)) {
            lasts[i] = Some(end);
        }
        let lasts: Vec<End> = lasts.into_iter().map(|end| end.expect("every read had a pass")).collect();

        // The beginning: align the reversed read prefix backwards from the end.
        let prefixes: Vec<Vec<i8>> = reads
            .iter()
            .zip(&lasts)
            .map(|(read, last)| read[..=last.read as usize].iter().rev().copied().collect())
            .collect();
        let passes: Vec<Pass<'_>> = wide
            .iter()
            .map(|&i| Pass {
                read: &prefixes[i],
                ref_len: (lasts[i].reference + 1) as usize,
                terminate: lasts[i].score,
            })
            .collect();
        let mut firsts: Vec<Option<End>> = vec![None; reads.len()];
        for (&i, end) in wide.iter().zip(sw_words(reference, true, &passes)) {
            firsts[i] = Some(end);
        }
        lasts
            .iter()
            .zip(firsts)
            .zip(&prefixes)
            .map(|((last, first), prefix)| {
                let first = first.unwrap_or_else(|| byte_pass(prefix, true, last.reference + 1, last.score as u8));
                Self {
                    score: last.score,
                    backward_score: first.score,
                    ref_begin: first.reference,
                    ref_end: last.reference,
                    read_begin: last.read - first.read,
                    read_end: last.read,
                    is_textbook: false,
                }
            })
            .collect()
    }

    /// The last pass of `ssw_align`: the operations between the ends.
    fn trace(&self, read: &[i8], reference: &[i8], matrix: &[i8; N * N], release: Release) -> Option<Vec<(u8, u32)>> {
        let sub_ref = (self.ref_end - self.ref_begin + 1) as usize;
        let sub_read = (self.read_end - self.read_begin + 1) as usize;
        if release == Release::V1_2_5 {
            let aligned = &reference[self.ref_begin as usize..=self.ref_end as usize];
            let read = &read[self.read_begin as usize..=self.read_end as usize];
            let trace = if self.is_textbook { trace::trace_the_best } else { trace::trace };
            if let Some(ops) = trace(aligned, read, i32::from(self.score)) {
                return Some(ops);
            }
        }
        let band_width = (sub_ref as i32 - sub_read as i32).abs() + 1;
        banded_sw(
            &reference[self.ref_begin as usize..],
            &read[self.read_begin as usize..],
            sub_ref,
            sub_read,
            i32::from(self.score),
            band_width,
            matrix,
            release,
        )
    }
}

/// `ssw_init(read, ..., score_size = 2)` then `ssw_align(..., flag = 0x0f, 0, 32767, maskLen)`.
fn ssw_align(read: &[i8], reference: &[i8], matrix: &[i8; N * N], _mask_len: i32) -> RawAlignment {
    let ends = Ends::find_each(&[read.to_vec()], reference, matrix).pop().expect("the read's");
    let cigar = if ends.ref_begin < 0 || ends.read_begin < 0 {
        // Nothing aligned (score 0): the C code runs the banded alignment on `ref - 1`, one
        // base before the reference, which gives a single `M`.
        vec![(b'M', 1)]
    } else {
        ends.trace(read, reference, matrix, Release::Bundled).expect("SSW trace back error")
    };
    RawAlignment {
        score1: ends.score,
        ref_begin1: ends.ref_begin,
        ref_end1: ends.ref_end,
        read_begin1: ends.read_begin,
        read_end1: ends.read_end,
        cigar,
    }
}

/// `banded_sw`: the traceback of the best alignment, widening the band until it reaches `score`
/// or, in 1.2.5, holds everything. `None` is that function's "Trace back error".
#[expect(clippy::too_many_arguments, reason = "the C function's own")]
fn banded_sw(
    reference: &[i8],
    read: &[i8],
    ref_len: usize,
    read_len: usize,
    score: i32,
    mut band_width: i32,
    matrix: &[i8; N * N],
    release: Release,
) -> Option<Vec<(u8, u32)>> {
    let (gap_o, gap_e) = (i32::from(GAP_OPEN), i32::from(GAP_EXTEND));
    let mut direction: Vec<i8>;
    let mut width_d;
    // Index of `(i, j)` in a band row (`set_u`), and in a direction row (`set_d`).
    let set_u = |w: i32, i: i32, j: i32| (j - (i - w).max(0) + 1) as usize;
    let set_d = |w: i32, i: i32, j: i32, p: i32| ((j - (i - w).max(0)) * 3 + p) as usize;
    loop {
        let width = (band_width * 2 + 3) as usize;
        width_d = (band_width * 2 + 1) as usize;
        let mut h_b = vec![0i32; width + 1];
        let mut e_b = vec![0i32; width + 1];
        let mut h_c = vec![0i32; width + 1];
        direction = vec![0i8; width_d * read_len * 3];
        let mut max = 0;
        for i in 0..read_len as i32 {
            let beg = (i - band_width).max(0);
            let end = (ref_len as i32 - 1).min(i + band_width);
            let edge = ((end + 1) as usize).min(width - 1);
            let mut f = 0;
            h_b[0] = 0;
            e_b[0] = 0;
            h_b[edge] = 0;
            e_b[edge] = 0;
            h_c[0] = 0;
            let line = width_d * i as usize * 3;
            let mut u = 0;
            for j in beg..=end {
                u = set_u(band_width, i, j);
                let e = set_u(band_width, i - 1, j);
                let b = set_u(band_width, i, j - 1);
                let d = set_u(band_width, i - 1, j - 1);
                let de = line + set_d(band_width, i, j, 0);
                let df = line + set_d(band_width, i, j, 1);
                let dh = line + set_d(band_width, i, j, 2);

                let temp1 = if i == 0 { -gap_o } else { h_b[e] - gap_o };
                let temp2 = if i == 0 { -gap_e } else { e_b[e] - gap_e };
                e_b[u] = temp1.max(temp2);
                direction[de] = if temp1 > temp2 { 3 } else { 2 };

                let temp1 = h_c[b] - gap_o;
                let temp2 = f - gap_e;
                f = temp1.max(temp2);
                direction[df] = if temp1 > temp2 { 5 } else { 4 };

                let e1 = e_b[u].max(0);
                let f1 = f.max(0);
                let temp1 = e1.max(f1);
                let temp2 = h_b[d] + i32::from(matrix[reference[j as usize] as usize * N + read[i as usize] as usize]);
                h_c[u] = temp1.max(temp2);
                max = max.max(h_c[u]);
                direction[dh] = if temp1 <= temp2 {
                    1
                } else if e1 > f1 {
                    direction[de]
                } else {
                    direction[df]
                };
            }
            h_b[1..=u].copy_from_slice(&h_c[1..=u]);
        }
        band_width *= 2;
        if max >= score || (release == Release::V1_2_5 && band_width as usize > ref_len.max(read_len)) {
            break;
        }
    }
    band_width /= 2;

    // Traceback from the end of both sequences. 1.2.5 goes on along the first base of the read,
    // and stops at the first of the reference.
    let (mut i, mut j) = (read_len as i32 - 1, ref_len as i32 - 1);
    let mut e = 0u32;
    let mut line = width_d as isize * i as isize * 3;
    let (mut op, mut prev_op) = (b'M', b'M');
    let mut matrix_id = 2;
    let mut cigar: Vec<(u8, u32)> = Vec::new();
    let goes_on = |i: i32, j: i32| match release {
        Release::Bundled => i > 0,
        Release::V1_2_5 => i >= 0 && j > 0,
    };
    while goes_on(i, j) {
        let cell = line + (j - (i - band_width).max(0)) as isize * 3 + matrix_id;
        match usize::try_from(cell).ok().and_then(|cell| direction.get(cell)).copied().unwrap_or(0) {
            1 => {
                i -= 1;
                j -= 1;
                matrix_id = 2;
                line -= width_d as isize * 3;
                op = b'M';
            }
            2 => {
                i -= 1;
                matrix_id = 0;
                line -= width_d as isize * 3;
                op = b'I';
            }
            3 => {
                i -= 1;
                matrix_id = 2;
                line -= width_d as isize * 3;
                op = b'I';
            }
            4 => {
                j -= 1;
                matrix_id = 1;
                op = b'D';
            }
            5 => {
                j -= 1;
                matrix_id = 2;
                op = b'D';
            }
            _ => return None,
        }
        if op == prev_op {
            e += 1;
        } else {
            cigar.push((prev_op, e));
            prev_op = op;
            e = 1;
        }
    }
    if op == b'M' {
        cigar.push((op, e + 1));
    } else {
        cigar.push((op, e));
        cigar.push((b'M', 1));
    }
    cigar.reverse();
    Some(cigar)
}

/// `ConvertAlignment` then `CalculateNumberMismatch`: soft clips around the traceback, with
/// each `M` split into `=` and `X` runs by comparing the translated bases.
fn match_mismatch_cigar(alignment: &Alignment, ops: &[(u8, u32)], reference: &[i8], query: &[i8]) -> String {
    use std::fmt::Write as _;
    let mut out = String::new();
    if ops.is_empty() {
        return out;
    }
    if alignment.query_begin > 0 {
        write!(out, "{}S", alignment.query_begin).expect("writing to a String cannot fail");
    }
    // Signed: `ref_begin` is -1 when nothing aligned, and the C code then compares a byte
    // before the reference, which is taken as a mismatch here.
    let mut r = i64::from(alignment.ref_begin);
    let mut q = i64::from(alignment.query_begin);
    let base = |seq: &[i8], i: i64| usize::try_from(i).ok().and_then(|i| seq.get(i)).copied();
    let (mut in_m, mut in_x) = (false, false);
    let (mut length_m, mut length_x) = (0u32, 0u32);
    let flush = |out: &mut String, in_m: &mut bool, in_x: &mut bool, length_m: &mut u32, length_x: &mut u32| {
        if *in_m {
            write!(out, "{length_m}=").expect("writing to a String cannot fail");
        } else if *in_x {
            write!(out, "{length_x}X").expect("writing to a String cannot fail");
        }
        (*in_m, *in_x, *length_m, *length_x) = (false, false, 0, 0);
    };
    for &(op, length) in ops {
        match op {
            b'M' => {
                for _ in 0..length {
                    let (rb, qb) = (base(reference, r), base(query, q));
                    if rb.is_none() || rb != qb {
                        if in_m {
                            write!(out, "{length_m}=").expect("writing to a String cannot fail");
                        }
                        length_m = 0;
                        length_x += 1;
                        (in_m, in_x) = (false, true);
                    } else {
                        if in_x {
                            write!(out, "{length_x}X").expect("writing to a String cannot fail");
                        }
                        length_m += 1;
                        length_x = 0;
                        (in_m, in_x) = (true, false);
                    }
                    r += 1;
                    q += 1;
                }
            }
            b'I' => {
                q += i64::from(length);
                flush(&mut out, &mut in_m, &mut in_x, &mut length_m, &mut length_x);
                write!(out, "{length}I").expect("writing to a String cannot fail");
            }
            b'D' => {
                r += i64::from(length);
                flush(&mut out, &mut in_m, &mut in_x, &mut length_m, &mut length_x);
                write!(out, "{length}D").expect("writing to a String cannot fail");
            }
            _ => {}
        }
    }
    flush(&mut out, &mut in_m, &mut in_x, &mut length_m, &mut length_x);
    let end = query.len() as i32 - alignment.query_end - 1;
    if end > 0 {
        write!(out, "{end}S").expect("writing to a String cannot fail");
    }
    out
}

/// Sequences for tests, as codes.
#[cfg(test)]
mod random {
    /// A xorshift generator.
    pub(super) struct Random(u64);

    impl Random {
        pub(super) fn new(seed: u64) -> Self {
            Self(seed)
        }

        pub(super) fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 % n as u64) as usize
        }

        /// A base, sometimes `N`.
        fn base(&mut self) -> i8 {
            if self.below(200) == 0 { 4 } else { self.below(4) as i8 }
        }

        fn bases(&mut self, n: usize) -> Vec<i8> {
            (0..n).map(|_| self.base()).collect()
        }

        /// Up to `longest` bases, a third of the time with a repeated unit in them.
        pub(super) fn reference(&mut self, longest: usize) -> Vec<i8> {
            let len = 1 + self.below(longest);
            let mut bases = self.bases(len);
            if self.below(3) == 0 {
                let len = 1 + self.below(30);
                let unit = self.bases(len);
                let at = self.below(bases.len());
                let times = self.below(12);
                bases.splice(at..at, unit.repeat(times));
                bases.truncate(longest);
            }
            bases
        }

        /// A part of `reference`, with bases changed, put in, left out and put for others, up to
        /// 100 at a time; or, now and then, something else.
        pub(super) fn read(&mut self, reference: &[i8]) -> Vec<i8> {
            if self.below(10) == 0 {
                let len = 1 + self.below(400);
                return self.bases(len);
            }
            let whole = self.below(2) == 0;
            let start = if whole { 0 } else { self.below(reference.len()) };
            let len = if whole { reference.len() } else { 1 + self.below(reference.len() - start) };
            let mut read = reference[start..start + len].to_vec();
            for _ in 0..self.below(6) {
                let at = self.below(read.len());
                let longest = if self.below(2) == 0 { 3 } else { 100 };
                let out = self.below(longest).min(read.len() - at);
                let len = self.below(longest);
                let other = self.bases(len);
                let mut others = [(at..at, other.clone()), (at..at + out, Vec::new()), (at..at + out, other)];
                let (range, bases) = std::mem::take(&mut others[self.below(3)]);
                read.splice(range, bases);
                if read.is_empty() {
                    read.push(0);
                }
            }
            for _ in 0..self.below(5) {
                let at = self.below(read.len());
                read[at] = self.base();
            }
            read
        }
    }
}

#[cfg(test)]
mod tests {
    use super::random::Random;
    use super::*;

    /// Opt-in: `SNV_SSW_CASES` holds `reference<TAB>query` lines and `SNV_SSW_EXPECTED`
    /// what the C library prints for them (`score ref_begin ref_end query_begin query_end
    /// cigar`, or `none`), e.g. from a harness linked against the original's
    /// `ssw.c`/`ssw_cpp.cpp`.
    #[test]
    fn matches_the_c_library() {
        let (Ok(cases), Ok(expected)) = (std::env::var("SNV_SSW_CASES"), std::env::var("SNV_SSW_EXPECTED")) else {
            return;
        };
        let cases = std::fs::read_to_string(cases).expect("cases");
        let expected = std::fs::read_to_string(expected).expect("expected");
        let mut checked = 0;
        for (case, want) in cases.lines().zip(expected.lines()) {
            let (reference, query) = case.split_once('\t').expect("two columns");
            let got = match Aligner::new(reference.as_bytes()).align(query.as_bytes()) {
                None => "none".to_owned(),
                Some(a) => format!(
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    a.score, a.ref_begin, a.ref_end, a.query_begin, a.query_end, a.cigar
                ),
            };
            assert_eq!(got, want, "case {case}");
            checked += 1;
        }
        assert!(checked > 0);
    }

    /// The kernels against the lane-by-lane emulation, both directions, with and without an early
    /// stop, several reads of different lengths at a time.
    #[test]
    fn kernels_match_the_emulation() {
        let mut random = Random::new(0x9e37_79b9_7f4a_7c15);
        let matrix = score_matrix();
        let bias = MISMATCH as u8;
        let (mut checked, mut overflowing) = (0, 0);
        for _ in 0..2000 {
            let reference = random.reference(400);
            let reads: Vec<Vec<i8>> = (0..=random.below(8)).map(|_| random.read(&reference)).collect();
            for reverse in [false, true] {
                let mut passes = Vec::new();
                let mut wanted = Vec::new();
                for read in &reads {
                    let (ref_len, read_len) = (1 + random.below(reference.len()), read.len() as i32);
                    let ref_len = if reverse { ref_len } else { reference.len() };
                    let span = ref_len as i32;
                    let word = profile(read, &matrix, 8, |v| v.map_or(0, i16::from));
                    let byte =
                        profile(read, &matrix, 16, |v| v.map_or(bias, |s| (i16::from(s) + i16::from(bias)) as u8));
                    let full = lanes::sw_word(&reference, reverse, span, read_len, &word, u16::MAX);
                    let terminate = if random.below(2) == 0 { full.score } else { u16::MAX };
                    passes.push(Pass { read, ref_len, terminate });
                    wanted.push(lanes::sw_word(&reference, reverse, span, read_len, &word, terminate));
                    if !reverse && is_too_much_for_bytes(read, &reference, &matrix, bias) {
                        assert_eq!(lanes::sw_byte(&reference, false, span, read_len, &byte, u8::MAX, bias).score, 255);
                        overflowing += 1;
                    }
                    let terminate = terminate.min(255) as u8;
                    assert_eq!(
                        sw_byte(&reference, reverse, span, read_len, &byte, terminate, bias),
                        lanes::sw_byte(&reference, reverse, span, read_len, &byte, terminate, bias)
                    );
                }
                assert_eq!(sw_words(&reference, reverse, &passes), wanted);
                #[cfg(target_arch = "x86_64")]
                x86::tests::each_width_finds(&reference, reverse, &passes, &wanted);
                checked += passes.len();
            }
        }
        assert!(checked > 10_000 && overflowing > 1000, "{checked} passes, {overflowing} too much for bytes");
    }

    /// The quick way to release 1.2.5's alignments gives those of its own passes, which a few reads
    /// are left to: such as have bases put for others, an insertion beside a deletion.
    #[test]
    fn the_quick_way_finds_what_the_library_does() {
        let mut random = Random::new(0xbb67_ae85_84ca_a73b);
        let (mut checked, mut left_to_it) = (0, 0);
        for _ in 0..4000 {
            let most = if random.below(20) == 0 { 3000 } else { 300 };
            let aligner = Aligner { reference: random.reference(most), matrix: score_matrix() };
            let reads: Vec<Vec<i8>> = (0..1 + random.below(9)).map(|_| random.read(&aligner.reference)).collect();
            let wanted = aligner.align_by_the_library(&reads);
            let letters: Vec<Vec<u8>> =
                reads.iter().map(|read| read.iter().map(|&code| b"ACGTN"[code as usize]).collect()).collect();
            let queries: Vec<&[u8]> = letters.iter().map(Vec::as_slice).collect();
            assert_eq!(aligner.align_each_1_2_5(&queries), wanted, "{:?} {reads:?}", aligner.reference);
            checked += reads.len();
            left_to_it += aligner
                .align_by_the_textbook((0..reads.len()).collect(), reads, &mut vec![None; queries.len()])
                .0
                .len();
        }
        assert!(checked > 15_000 && left_to_it > 100, "{checked} reads, {left_to_it} left to the library's passes");
        assert!(left_to_it * 2 < checked || !cfg!(target_arch = "x86_64"), "{left_to_it} of {checked}");
    }

    /// Several reads at once give what each alone does, empty ones and unlike ones among them.
    #[test]
    fn reads_do_not_depend_on_each_other() {
        let mut random = Random::new(0x1357_9bdf_0246_8ace);
        for _ in 0..500 {
            let letters = |codes: &[i8]| codes.iter().map(|&code| b"ACGTN"[code as usize]).collect::<Vec<u8>>();
            let reference = random.reference(300);
            let mut reads: Vec<Vec<u8>> = (0..10).map(|_| letters(&random.read(&reference))).collect();
            reads[random.below(10)].clear();
            let aligner = Aligner::new(&letters(&reference));
            let reads: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
            let alone: Vec<Option<LocalAlignment>> = reads.iter().map(|read| aligner.align_1_2_5(read)).collect();
            assert_eq!(aligner.align_each_1_2_5(&reads), alone);
        }
        assert_eq!(Aligner::new(b"").align_each_1_2_5(&[b"ACGT", b""]), [None, None]);
    }

    /// The `M`, `I` and `D` operations of a cigar with `=` and `X`.
    fn operations(cigar: &str) -> Vec<(u8, u32)> {
        let mut ops: Vec<(u8, u32)> = Vec::new();
        for part in cigar.split_inclusive(|c: char| !c.is_ascii_digit()) {
            let (len, op) = part.split_at(part.len() - 1);
            let len: u32 = len.parse().expect("a length");
            let op = if matches!(op, "=" | "X") { b'M' } else { op.as_bytes()[0] };
            match ops.last_mut() {
                Some(last) if last.0 == op => last.1 += len,
                _ if op == b'S' => {}
                _ => ops.push((op, len)),
            }
        }
        ops
    }

    /// The two releases differ only where the bundled one goes on widening its band, or its
    /// traceback runs past an end: not on reads that resemble the reference.
    #[test]
    fn releases_agree_on_reads_of_the_reference() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % n as u64) as usize
        };
        for _ in 0..2000 {
            let reference: Vec<u8> = (0..1 + next(300)).map(|_| b"ACGT"[next(4)]).collect();
            let start = next(reference.len());
            let mut read = reference[start..start + 1 + next(reference.len() - start)].to_vec();
            for _ in 0..next(6) {
                let at = next(read.len());
                let edit = next(3);
                if edit == 0 {
                    read[at] = b"ACGT"[next(4)];
                } else if edit == 1 {
                    read.insert(at, b"ACGT"[next(4)]);
                } else if read.len() > 1 {
                    read.remove(at);
                }
            }
            let aligner = Aligner::new(&reference);
            let bundled = aligner.align(&read).expect("neither is empty");
            let Some(new) = aligner.align_1_2_5(&read) else {
                assert_eq!(bundled.score, 0);
                continue;
            };
            assert_eq!(
                (bundled.score, bundled.ref_begin as u32, bundled.query_begin as u32, bundled.query_end as u32),
                (new.score, new.ref_begin, new.query_begin, new.query_end)
            );
            assert_eq!(operations(&bundled.cigar), new.ops);
        }
    }

    #[test]
    fn release_1_2_5_leaves_out_clips_and_finds_nothing_in_n() {
        let aligner = Aligner::new(b"GGGGGACGTTCGTACGTAAAAA");
        let a = aligner.align_1_2_5(b"CCACGTACGTACGT").expect("aligned");
        assert_eq!((a.score, a.ref_begin, a.query_begin, a.query_end), (4 * 11 - 6, 5, 2, 13));
        assert_eq!(a.ops, [(b'M', 12)]);
        assert_eq!(aligner.align_1_2_5(b"NNNN"), None);
    }

    #[test]
    fn exact_match_is_all_equal() {
        let aligner = Aligner::new(b"TTTTACGTACGTGGCCAATTGG");
        let a = aligner.align(b"ACGTACGTGG").expect("aligned");
        assert_eq!((a.score, a.ref_begin, a.ref_end, a.query_begin, a.query_end), (40, 4, 13, 0, 9));
        assert_eq!(a.cigar, "10=");
    }

    #[test]
    fn mismatches_and_clips() {
        let aligner = Aligner::new(b"GGGGGACGTTCGTACGTAAAAA");
        let a = aligner.align(b"CCACGTACGTACGT").expect("aligned");
        assert_eq!(a.cigar, "2S4=1X7=");
        assert_eq!(a.score, 4 * 11 - 6);
    }
}

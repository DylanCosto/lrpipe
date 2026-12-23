//! `sw_sse2_byte` and `sw_sse2_word` on x86-64: the values they give, for less work.
//!
//! An insertion can go on from one lane into the next. The original finds out how far with its
//! lazy-F loop, down the column once for each lane it passes: most of its time. Here the score with
//! which it enters each lane is worked out for all lanes at once, as it falls by the same for every
//! base, and one more pass applies it. As in the original, that pass corrects `H` and not `E`.
//!
//! The 16-bit pass also takes several queries side by side where registers are wide enough (AVX2,
//! AVX-512). Each keeps SSE2's eight lanes, on which the scores depend.

use std::arch::x86_64::{
    __m128i, __m256i, __m512i, _mm_adds_epi16, _mm_adds_epu8, _mm_and_si128, _mm_andnot_si128, _mm_cmpeq_epi8,
    _mm_cmpeq_epi16, _mm_cmpgt_epi16, _mm_cvtsi128_si32, _mm_loadu_si128, _mm_max_epi16, _mm_max_epu8,
    _mm_movemask_epi8, _mm_or_si128, _mm_packs_epi16, _mm_set1_epi8, _mm_set1_epi16, _mm_setzero_si128, _mm_slli_si128,
    _mm_srli_si128, _mm_storeu_si128, _mm_subs_epu8, _mm_subs_epu16, _mm256_adds_epi16, _mm256_and_si256,
    _mm256_andnot_si256, _mm256_blendv_epi8, _mm256_cmpeq_epi16, _mm256_cmpgt_epi16, _mm256_loadu_si256,
    _mm256_max_epi16, _mm256_movemask_epi8, _mm256_or_si256, _mm256_set1_epi16, _mm256_slli_si256, _mm256_storeu_si256,
    _mm256_subs_epu16, _mm512_adds_epi16, _mm512_and_si512, _mm512_andnot_si512, _mm512_bslli_epi128,
    _mm512_cmpeq_epi16_mask, _mm512_cmpgt_epi16_mask, _mm512_loadu_si512, _mm512_mask_blend_epi16, _mm512_max_epi16,
    _mm512_or_si512, _mm512_set1_epi16, _mm512_storeu_si512, _mm512_subs_epu16,
};

use super::{End, GAP_EXTEND, GAP_OPEN, MATCH, MISMATCH, Pass};

/// Words of SSE2's registers, over which one query is spread.
const LANES: usize = 8;

/// Queries one register holds at most.
const MOST: usize = 4;

/// Stands for a base in what fills up a query's last lanes. It scores nothing.
const PADDING: i16 = 5;

/// Stands for a base in rows a shorter query does not have. Nothing gets past it.
const BEYOND: i16 = 6;

/// [`LANES`] words for each of a few queries. A value exists only on a CPU with its instructions.
trait Words: Copy {
    const QUERIES: usize;

    /// The same word everywhere.
    ///
    /// # Safety
    ///
    /// The CPU must have the type's instructions.
    unsafe fn splat(word: i16) -> Self;

    /// `words`, of which there must be as many as fit.
    ///
    /// # Safety
    ///
    /// The CPU must have the type's instructions.
    unsafe fn load(words: &[i16]) -> Self;

    /// The words, the first of [`MOST`] times [`LANES`].
    fn words(self) -> [i16; MOST * LANES];

    fn adds(self, other: Self) -> Self;
    /// Unsigned, down to 0.
    fn subs(self, other: Self) -> Self;
    fn max(self, other: Self) -> Self;
    fn and(self, other: Self) -> Self;
    fn or(self, other: Self) -> Self;
    /// The bits that `other` does not have.
    fn without(self, other: Self) -> Self;
    /// Each query's words moved up by `BYTES`, zeros first.
    fn up<const BYTES: i32>(self) -> Self;
    /// `then` where this equals `other`, else `otherwise`.
    fn if_equal(self, other: Self, then: Self, otherwise: Self) -> Self;
    /// A bit for each word that equals `other`'s.
    fn equal(self, other: Self) -> u32;
    fn is_any_greater(self, other: Self) -> bool;
}

/// Implements [`Words`] for a register type, given its instructions.
macro_rules! words {
    (
        $name:ident($register:ty), $queries:literal, $splat:ident, $load:ident, $store:ident, $adds:ident, $subs:ident,
        $max:ident, $and:ident, $or:ident, $andnot:ident, $up:ident, $if_equal:expr, $equal:expr, $any_greater:expr
    ) => {
        #[derive(Clone, Copy)]
        struct $name($register);

        // SAFETY of the blocks: a value, or the caller's promise, says that the CPU has the
        // instructions; loads and stores are unaligned and of as many bytes as the slices hold.
        impl Words for $name {
            const QUERIES: usize = $queries;

            #[inline(always)]
            unsafe fn splat(word: i16) -> Self {
                // SAFETY: as above.
                Self(unsafe { $splat(word) })
            }

            #[inline(always)]
            unsafe fn load(words: &[i16]) -> Self {
                assert_eq!(words.len(), $queries * LANES, "a register's worth of words");
                // SAFETY: as above.
                Self(unsafe { $load(words.as_ptr().cast()) })
            }

            #[inline(always)]
            fn words(self) -> [i16; MOST * LANES] {
                let mut out = [0; MOST * LANES];
                // SAFETY: as above.
                unsafe { $store(out.as_mut_ptr().cast(), self.0) };
                out
            }

            #[inline(always)]
            fn adds(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $adds(self.0, other.0) })
            }

            #[inline(always)]
            fn subs(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $subs(self.0, other.0) })
            }

            #[inline(always)]
            fn max(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $max(self.0, other.0) })
            }

            #[inline(always)]
            fn and(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $and(self.0, other.0) })
            }

            #[inline(always)]
            fn or(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $or(self.0, other.0) })
            }

            #[inline(always)]
            fn without(self, other: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $andnot(other.0, self.0) })
            }

            #[inline(always)]
            fn up<const BYTES: i32>(self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $up::<BYTES>(self.0) })
            }

            #[inline(always)]
            fn if_equal(self, other: Self, then: Self, otherwise: Self) -> Self {
                // SAFETY: as above.
                Self(unsafe { $if_equal(self.0, other.0, then.0, otherwise.0) })
            }

            #[inline(always)]
            fn equal(self, other: Self) -> u32 {
                // SAFETY: as above.
                unsafe { $equal(self.0, other.0) }
            }

            #[inline(always)]
            fn is_any_greater(self, other: Self) -> bool {
                // SAFETY: as above.
                unsafe { $any_greater(self.0, other.0) }
            }
        }
    };
}

words!(
    One(__m128i),
    1,
    _mm_set1_epi16,
    _mm_loadu_si128,
    _mm_storeu_si128,
    _mm_adds_epi16,
    _mm_subs_epu16,
    _mm_max_epi16,
    _mm_and_si128,
    _mm_or_si128,
    _mm_andnot_si128,
    _mm_slli_si128,
    |a, b, then, otherwise| {
        let equal = _mm_cmpeq_epi16(a, b);
        _mm_or_si128(_mm_and_si128(equal, then), _mm_andnot_si128(equal, otherwise))
    },
    |a, b| _mm_movemask_epi8(_mm_packs_epi16(_mm_cmpeq_epi16(a, b), _mm_setzero_si128())) as u32,
    |a, b| _mm_movemask_epi8(_mm_cmpgt_epi16(a, b)) != 0
);

words!(
    Two(__m256i),
    2,
    _mm256_set1_epi16,
    _mm256_loadu_si256,
    _mm256_storeu_si256,
    _mm256_adds_epi16,
    _mm256_subs_epu16,
    _mm256_max_epi16,
    _mm256_and_si256,
    _mm256_or_si256,
    _mm256_andnot_si256,
    _mm256_slli_si256,
    |a, b, then, otherwise| _mm256_blendv_epi8(otherwise, then, _mm256_cmpeq_epi16(a, b)),
    |a, b| {
        // Two bits a word: every second one, closed up.
        let mut bits = _mm256_movemask_epi8(_mm256_cmpeq_epi16(a, b)) as u32 & 0x5555_5555;
        for (shift, mask) in [(1, 0x3333_3333), (2, 0x0f0f_0f0f), (4, 0x00ff_00ff), (8, 0x0000_ffff)] {
            bits = (bits | bits >> shift) & mask;
        }
        bits
    },
    |a, b| _mm256_movemask_epi8(_mm256_cmpgt_epi16(a, b)) != 0
);

words!(
    Four(__m512i),
    4,
    _mm512_set1_epi16,
    _mm512_loadu_si512,
    _mm512_storeu_si512,
    _mm512_adds_epi16,
    _mm512_subs_epu16,
    _mm512_max_epi16,
    _mm512_and_si512,
    _mm512_or_si512,
    _mm512_andnot_si512,
    _mm512_bslli_epi128,
    |a, b, then, otherwise| _mm512_mask_blend_epi16(_mm512_cmpeq_epi16_mask(a, b), otherwise, then),
    |a, b| _mm512_cmpeq_epi16_mask(a, b),
    |a, b| _mm512_cmpgt_epi16_mask(a, b) != 0
);

/// `sw_sse2_word` for each of `passes`, all in one direction.
pub(super) fn sw_words(reference: &[i8], reverse: bool, passes: &[Pass<'_>]) -> Vec<End> {
    type Kernel = unsafe fn(&[i8], bool, &[Pass<'_>]) -> [End; MOST];
    let (kernel, queries): (Kernel, usize) = if passes.len() == 1 {
        (one_query, One::QUERIES)
    } else if is_x86_feature_detected!("avx512bw") {
        (four_queries, Four::QUERIES)
    } else if is_x86_feature_detected!("avx2") {
        (two_queries, Two::QUERIES)
    } else {
        (one_query, One::QUERIES)
    };
    // Those of like length go together.
    let mut order: Vec<usize> = (0..passes.len()).collect();
    order.sort_by_key(|&i| passes[i].read.len());
    let mut ends = vec![End::default(); passes.len()];
    for some in order.chunks(queries) {
        let together: Vec<Pass<'_>> = some.iter().map(|&i| passes[i]).collect();
        // SAFETY: the kernel's instructions were just looked for; x86-64 always has SSE2.
        let found = unsafe { kernel(reference, reverse, &together) };
        for (&i, end) in some.iter().zip(found) {
            ends[i] = end;
        }
    }
    ends
}

#[target_feature(enable = "avx512f,avx512bw")]
fn four_queries(reference: &[i8], reverse: bool, passes: &[Pass<'_>]) -> [End; MOST] {
    // SAFETY: this function has the instructions.
    unsafe { word_kernel::<Four>(reference, reverse, passes) }
}

#[target_feature(enable = "avx2")]
fn two_queries(reference: &[i8], reverse: bool, passes: &[Pass<'_>]) -> [End; MOST] {
    // SAFETY: this function has the instructions.
    unsafe { word_kernel::<Two>(reference, reverse, passes) }
}

#[target_feature(enable = "sse2")]
fn one_query(reference: &[i8], reverse: bool, passes: &[Pass<'_>]) -> [End; MOST] {
    // SAFETY: this function has the instructions.
    unsafe { word_kernel::<One>(reference, reverse, passes) }
}

/// Where a query stands in a pass.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stage {
    /// Its first column is yet to come.
    Waiting,
    Running,
    /// It reached the score to stop at.
    Done,
}

/// One query as it is passed over.
struct Running {
    stage: Stage,
    /// Rows its bases take.
    rows: usize,
    end: End,
    /// Whether the last column was its best, so that where the best score lies in it is not known yet.
    rising: bool,
}

/// The first row and lane of a query, as the base they are for, at which a column has `score`.
#[inline(always)]
fn first_with<V: Words>(column: &[V], query: usize, rows: usize, score: V) -> i32 {
    let mut found = None;
    // The lanes that could still hold an earlier base.
    let mut lanes = LANES as u32;
    for (row, &words) in column[..rows].iter().enumerate() {
        let equal = words.equal(score) >> (query * LANES) & ((1 << lanes) - 1);
        if equal != 0 {
            lanes = equal.trailing_zeros();
            found = Some(row + lanes as usize * rows);
            if lanes == 0 {
                break;
            }
        }
    }
    found.expect("the best score is in the column it was taken from") as i32
}

/// Passes over the reference with as many queries as `V` holds, or fewer.
///
/// # Safety
///
/// The CPU must have the instructions of `V`.
#[inline(always)]
unsafe fn word_kernel<V: Words>(reference: &[i8], reverse: bool, passes: &[Pass<'_>]) -> [End; MOST] {
    // SAFETY: the caller's promise.
    let splat = |word: i16| unsafe { V::splat(word) };
    // SAFETY: the caller's promise.
    let load = |words: &[i16]| unsafe { V::load(words) };
    // One word for each query, over its lanes.
    let for_each = |word: &dyn Fn(usize) -> i16| {
        let words: [i16; MOST * LANES] = std::array::from_fn(|i| word(i / LANES));
        load(&words[..V::QUERIES * LANES])
    };
    assert!(passes.len() <= V::QUERIES, "{} queries at once", passes.len());
    let mut queries: [Running; MOST] = std::array::from_fn(|q| Running {
        stage: if q < passes.len() { Stage::Waiting } else { Stage::Done },
        rows: passes.get(q).map_or(0, |pass| pass.read.len().div_ceil(LANES)),
        end: End::default(),
        rising: false,
    });
    let rows = queries.iter().map(|query| query.rows).max().unwrap_or(0);
    // The rows at which queries end, and which end there.
    let mut lasts: Vec<usize> = queries.iter().map(|query| query.rows).filter(|&rows| rows > 0).collect();
    lasts.sort_unstable();
    lasts.dedup();
    let ending: Vec<(usize, V)> =
        lasts.iter().map(|&last| (last, for_each(&|q| if queries[q].rows == last { -1 } else { 0 }))).collect();

    // The queries' bases as they lie in the lanes, and what each scores against each base.
    let width = V::QUERIES * LANES;
    let mut bases = vec![BEYOND; rows * width];
    for (q, pass) in passes.iter().enumerate() {
        let own = queries[q].rows;
        for (lane, part) in (0..LANES).zip(pass.read.chunks(own).chain(std::iter::repeat(&[][..]))) {
            for row in 0..own {
                bases[row * width + q * LANES + lane] = part.get(row).map_or(PADDING, |&base| i16::from(base));
            }
        }
    }
    let bases: Vec<V> = bases.chunks_exact(width).map(load).collect();
    let unlike: Vec<V> = bases
        .iter()
        .map(|base| {
            let padding = base.if_equal(splat(PADDING), splat(0), splat(-i16::from(MISMATCH)));
            base.if_equal(splat(BEYOND), splat(i16::MIN), padding)
        })
        .collect();
    let scores: Vec<Vec<V>> = (0..4)
        .map(|like| {
            let like = splat(like);
            bases
                .iter()
                .zip(&unlike)
                .map(|(base, &other)| base.if_equal(like, splat(i16::from(MATCH)), other))
                .collect()
        })
        .chain([unlike.clone()])
        .collect();

    let zero = splat(0);
    let (gap_open, gap_extend) = (splat(i16::from(GAP_OPEN)), splat(i16::from(GAP_EXTEND)));
    // What an insertion loses over one lane, two, and four.
    let [over_one, over_two, over_four] = [1, 2, 4].map(|lanes| {
        let loss = |q: usize| u16::try_from(lanes * queries[q].rows * usize::from(GAP_EXTEND)).unwrap_or(u16::MAX);
        for_each(&|q| loss(q) as i16)
    });
    let (mut store, mut last_store, mut gaps) = (vec![zero; rows], vec![zero; rows], vec![zero; rows]);
    let columns = passes.iter().map(|pass| pass.ref_len).max().unwrap_or(0);
    let mut unfinished = passes.len();
    for step in 0..columns {
        let column = if reverse { columns - 1 - step } else { step };
        for (q, pass) in passes.iter().enumerate() {
            let starts = queries[q].stage == Stage::Waiting && (!reverse || column < pass.ref_len);
            if starts {
                queries[q].stage = Stage::Running;
                let own = for_each(&|other| if other == q { -1 } else { 0 });
                if step > 0 {
                    for words in store.iter_mut().chain(&mut gaps) {
                        *words = words.without(own);
                    }
                }
            }
        }

        std::mem::swap(&mut store, &mut last_store);
        let mut h = zero;
        for &(last, own) in &ending {
            h = h.or(last_store[last - 1].and(own));
        }
        h = h.up::<2>();
        let (mut highest, mut f, mut leaving, mut from) = (zero, zero, zero, 0);
        let scores = &scores[reference[column] as usize];
        for &(last, own) in &ending {
            let rows = from..last;
            let before = last_store[rows.clone()].iter().zip(&scores[rows.clone()]);
            for ((new, e), (&old, &score)) in store[rows.clone()].iter_mut().zip(&mut gaps[rows]).zip(before) {
                h = h.adds(score).max(*e).max(f);
                highest = highest.max(h);
                *new = h;
                let opened = h.subs(gap_open);
                *e = e.subs(gap_extend).max(opened);
                f = f.subs(gap_extend).max(opened);
                h = old;
            }
            leaving = leaving.or(f.and(own));
            f = f.without(own);
            from = last;
        }

        // How the insertions that leave a lane enter the next, and those after it.
        let mut f = leaving.up::<2>();
        f = f.max(f.subs(over_one).up::<2>());
        f = f.max(f.subs(over_two).up::<4>());
        f = f.max(f.subs(over_four).up::<8>());
        for some in store.chunks_mut(4) {
            let mut h = zero;
            for words in some {
                h = words.max(f);
                highest = highest.max(h);
                *words = h;
                f = f.subs(gap_extend);
            }
            // From here on no insertion is better than what was there.
            if !f.is_any_greater(h.subs(gap_open)) {
                break;
            }
        }

        let highest = highest.words();
        for (q, query) in queries.iter_mut().enumerate().filter(|(_, query)| query.stage == Stage::Running) {
            let lanes = &highest[q * LANES..][..LANES];
            let top = lanes.iter().fold(0, |top, &word| top.max(word)) as u16;
            if top > query.end.score {
                query.end.score = top;
                query.end.reference = column as i32;
                query.rising = true;
            } else if query.rising {
                query.end.read = first_with(&last_store, q, query.rows, splat(query.end.score as i16));
                query.rising = false;
            }
            if top == passes[q].terminate {
                query.stage = Stage::Done;
                unfinished -= 1;
            }
            if query.rising && (query.stage == Stage::Done || step + 1 == columns) {
                query.end.read = first_with(&store, q, query.rows, splat(query.end.score as i16));
                query.rising = false;
            }
        }
        if unfinished == 0 {
            break;
        }
    }
    let mut ends = queries.map(|query| query.end);
    for (end, pass) in ends.iter_mut().zip(passes) {
        end.read = end.read.min(pass.read.len() as i32 - 1);
    }
    ends
}

/// The query profile of the 8-bit pass as vectors.
#[target_feature(enable = "sse2")]
fn vectors(profile: &[u8]) -> Vec<__m128i> {
    // SAFETY: each chunk holds 16 bytes; the load is unaligned.
    profile.as_chunks::<16>().0.iter().map(|c| unsafe { _mm_loadu_si128(c.as_ptr().cast::<__m128i>()) }).collect()
}

#[target_feature(enable = "sse2")]
fn bytes(v: __m128i) -> [u8; 16] {
    let mut out = [0u8; 16];
    // SAFETY: `out` holds 16 bytes; the store is unaligned.
    unsafe { _mm_storeu_si128(out.as_mut_ptr().cast::<__m128i>(), v) };
    out
}

/// `max16`: the largest unsigned byte.
#[target_feature(enable = "sse2")]
fn max_u8(v: __m128i) -> u8 {
    let v = _mm_max_epu8(v, _mm_srli_si128::<8>(v));
    let v = _mm_max_epu8(v, _mm_srli_si128::<4>(v));
    let v = _mm_max_epu8(v, _mm_srli_si128::<2>(v));
    let v = _mm_max_epu8(v, _mm_srli_si128::<1>(v));
    _mm_cvtsi128_si32(v) as u8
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
    // SAFETY: x86-64 always has SSE2.
    unsafe { byte_kernel(reference, reverse, ref_len, read_len, profile, terminate, bias) }
}

#[target_feature(enable = "sse2")]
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
    let profile = vectors(profile);
    let zero = _mm_setzero_si128();
    let mut max: u8 = 0;
    let mut end_read = read_len - 1;
    let mut end_ref: i32 = -1;
    let mut store = vec![zero; seg_len];
    let mut load = vec![zero; seg_len];
    let mut pv_e = vec![zero; seg_len];
    let mut hmax = vec![zero; seg_len];
    let gap_o = _mm_set1_epi8(GAP_OPEN as i8);
    let gap_e = _mm_set1_epi8(GAP_EXTEND as i8);
    let v_bias = _mm_set1_epi8(bias as i8);
    // What an insertion loses over so many lanes.
    let over =
        |lanes: usize| _mm_set1_epi8(u8::try_from(lanes * seg_len * usize::from(GAP_EXTEND)).unwrap_or(u8::MAX) as i8);
    let (over_1, over_2, over_4, over_8) = (over(1), over(2), over(4), over(8));
    let mut max_score = zero;
    let mut max_mark = zero;
    let (begin, end, step) = if reverse { (ref_len - 1, -1, -1) } else { (0, ref_len, 1) };
    let mut i = begin;
    while i != end {
        let mut v_f = zero;
        let mut max_column = zero;
        let mut v_h = _mm_slli_si128::<1>(store[seg_len - 1]);
        let base = reference[i as usize] as usize;
        let v_p = &profile[base * seg_len..(base + 1) * seg_len];
        std::mem::swap(&mut load, &mut store);
        for j in 0..seg_len {
            v_h = _mm_adds_epu8(v_h, v_p[j]);
            v_h = _mm_subs_epu8(v_h, v_bias);
            let mut e = pv_e[j];
            v_h = _mm_max_epu8(v_h, e);
            v_h = _mm_max_epu8(v_h, v_f);
            max_column = _mm_max_epu8(max_column, v_h);
            store[j] = v_h;
            v_h = _mm_subs_epu8(v_h, gap_o);
            e = _mm_subs_epu8(e, gap_e);
            e = _mm_max_epu8(e, v_h);
            pv_e[j] = e;
            v_f = _mm_subs_epu8(v_f, gap_e);
            v_f = _mm_max_epu8(v_f, v_h);
            v_h = load[j];
        }
        // Instead of the lazy-F loop.
        v_f = _mm_slli_si128::<1>(v_f);
        v_f = _mm_max_epu8(v_f, _mm_slli_si128::<1>(_mm_subs_epu8(v_f, over_1)));
        v_f = _mm_max_epu8(v_f, _mm_slli_si128::<2>(_mm_subs_epu8(v_f, over_2)));
        v_f = _mm_max_epu8(v_f, _mm_slli_si128::<4>(_mm_subs_epu8(v_f, over_4)));
        v_f = _mm_max_epu8(v_f, _mm_slli_si128::<8>(_mm_subs_epu8(v_f, over_8)));
        for slot in &mut store {
            // From here on no insertion is better than what was there.
            let better = _mm_subs_epu8(v_f, _mm_subs_epu8(*slot, gap_o));
            if _mm_movemask_epi8(_mm_cmpeq_epi8(better, zero)) == 0xffff {
                break;
            }
            *slot = _mm_max_epu8(*slot, v_f);
            max_column = _mm_max_epu8(max_column, *slot);
            v_f = _mm_subs_epu8(v_f, gap_e);
        }
        max_score = _mm_max_epu8(max_score, max_column);
        if _mm_movemask_epi8(_mm_cmpeq_epi8(max_mark, max_score)) != 0xffff {
            max_mark = max_score;
            let temp = max_u8(max_score);
            if temp > max {
                max = temp;
                if u32::from(max) + u32::from(bias) >= 255 {
                    break;
                }
                end_ref = i;
                hmax.copy_from_slice(&store);
            }
        }
        if max_u8(max_column) == terminate {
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

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    /// Holds the kernel of each register width this CPU has to what `passes` should find.
    pub(crate) fn each_width_finds(reference: &[i8], reverse: bool, passes: &[Pass<'_>], wanted: &[End]) {
        for (pass, want) in passes.iter().zip(wanted) {
            // SAFETY: x86-64 always has SSE2.
            assert_eq!(unsafe { one_query(reference, reverse, &[*pass]) }[0], *want);
        }
        if is_x86_feature_detected!("avx2") {
            for (passes, wanted) in passes.chunks(2).zip(wanted.chunks(2)) {
                // SAFETY: the CPU was just asked.
                assert_eq!(&unsafe { two_queries(reference, reverse, passes) }[..wanted.len()], wanted);
            }
        }
        if is_x86_feature_detected!("avx512bw") {
            for (passes, wanted) in passes.chunks(4).zip(wanted.chunks(4)) {
                // SAFETY: the CPU was just asked.
                assert_eq!(&unsafe { four_queries(reference, reverse, passes) }[..wanted.len()], wanted);
            }
        }
    }
}

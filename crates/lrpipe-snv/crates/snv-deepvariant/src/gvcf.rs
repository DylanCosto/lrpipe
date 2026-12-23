//! How sure the reads make DeepVariant that a position is as the reference is, and the blocks of
//! positions its gVCF records hold.

use std::sync::LazyLock;

use crate::alleles::is_canonical;
use crate::math::normalize_log10;
use crate::regions::{Interval, Ploidy};

/// The chance that a read is wrong, which DeepVariant keeps as a `float`.
const ERROR: f64 = 0.001_f32 as f64;

/// The highest genotype quality.
const MAX_QUALITY: f64 = 50.0;

/// The qualities a block may span.
const QUALITY_BIN: u8 = 5;

/// Depths above this are scaled down to it.
const MAX_DEPTH: u32 = 100;

/// What a number of reads, some of which show the reference, says of a position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Confidence {
    /// The quality of the genotype 0/0.
    pub quality: u8,
    /// The first quality of `quality`'s bin: positions of a block share it.
    bin: u8,
    /// Whether 0/0 is the likeliest genotype.
    pub is_reference: bool,
    /// The `log10` probabilities of 0/0, 0/1 and 1/1.
    pub likelihoods: [f64; 3],
}

/// The `log10` probability of a genotype that cannot be.
const IMPOSSIBLE: f64 = -999.0;

/// The confidence for every depth to [`MAX_DEPTH`] and number of reads that show the reference,
/// where a genome has one copy and where it has two.
static CONFIDENCES: [LazyLock<Vec<Confidence>>; 2] =
    [LazyLock::new(|| Confidence::table(Ploidy::Haploid)), LazyLock::new(|| Confidence::table(Ploidy::Diploid))];

impl Confidence {
    fn table(ploidy: Ploidy) -> Vec<Self> {
        (0..=MAX_DEPTH)
            .flat_map(|depth| (0..=depth).map(move |reference| Self::new(reference, depth, ploidy)))
            .collect()
    }

    fn new(reference: u32, depth: u32, ploidy: Ploidy) -> Self {
        let mut likelihoods = if depth == 0 {
            [-1.0; 3]
        } else {
            let (reference, other) = (f64::from(reference), f64::from(depth - reference));
            let ln_10 = 10_f64.ln();
            let (wrong, right) = (ERROR.ln() / ln_10, (-ERROR).ln_1p() / ln_10);
            [
                reference * right + other * wrong,
                -f64::from(depth) * 2_f64.ln() / ln_10,
                reference * wrong + other * right,
            ]
        };
        if ploidy == Ploidy::Haploid {
            likelihoods[1] = IMPOSSIBLE;
        }
        normalize_log10(&mut likelihoods);
        let error = (1.0 - 10_f64.powf(likelihoods[0])).log10();
        let quality = if error.is_finite() { (-10.0 * error).floor().min(MAX_QUALITY) } else { MAX_QUALITY } as u8;
        Self {
            quality,
            bin: quality.checked_sub(1).map_or(0, |q| q / QUALITY_BIN * QUALITY_BIN + 1),
            is_reference: likelihoods[0] >= likelihoods[1] && likelihoods[0] >= likelihoods[2],
            likelihoods,
        }
    }

    /// The confidence where `reference` of `depth` reads show the reference.
    #[must_use]
    pub fn of(reference: u32, depth: u32, ploidy: Ploidy) -> &'static Self {
        &CONFIDENCES[ploidy as usize][Self::index(reference, depth)]
    }

    /// Its place in either table of [`CONFIDENCES`].
    fn index(reference: u32, depth: u32) -> usize {
        let (reference, depth) = if depth > MAX_DEPTH {
            let share = f64::from(reference) / f64::from(depth);
            ((share * f64::from(MAX_DEPTH)).ceil() as u32, MAX_DEPTH)
        } else {
            (reference, depth)
        };
        (depth * (depth + 1) / 2 + reference) as usize
    }
}

/// Neighbouring positions without a variant that one gVCF record stands for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Block {
    /// The positions.
    pub interval: Interval,
    /// The lowest depth among them.
    pub min_depth: u32,
    /// How sure the reads make it that the positions are as the reference is: what they say of the
    /// first position with the lowest quality.
    pub confidence: &'static Confidence,
}

/// Appends the blocks of the positions from `start` on to `blocks`.
///
/// `depths` are the positions' reads that show the reference and their reads in all, `contig` the
/// contig's bases and `ploidy` says how many copies there are of the one at a position. Positions
/// whose base is not A, C, G or T are in no block, and one where 0/0 is not the likeliest genotype
/// is a block of its own.
pub fn blocks(
    start: u32,
    depths: impl Iterator<Item = (u32, u32)>,
    contig: &[u8],
    blocks: &mut Vec<Block>,
    ploidy: impl Fn(u32) -> Ploidy,
) {
    // The last block, while a position may still join it.
    let mut open: Option<Block> = None;
    for (position, (reference, depth)) in (start..).zip(depths) {
        if !is_canonical(contig[position as usize]) {
            blocks.extend(open.take());
            continue;
        }
        let confidence = Confidence::of(reference, depth, ploidy(position));
        match &mut open {
            Some(block)
                if confidence.is_reference
                    && block.confidence.is_reference
                    && confidence.bin == block.confidence.bin =>
            {
                block.interval.end = position + 1;
                block.min_depth = block.min_depth.min(depth);
                if confidence.quality < block.confidence.quality {
                    block.confidence = confidence;
                }
            }
            _ => {
                let interval = Interval { start: position, end: position + 1 };
                blocks.extend(open.replace(Block { interval, min_depth: depth, confidence }));
            }
        }
    }
    blocks.extend(open);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deeper_positions_are_scaled_to_a_hundred_reads() {
        assert_eq!(Confidence::index(7, 100), 5_057);
        assert_eq!(Confidence::index(0, 0), 0);
        // 150 of 201 reads are 74.6 of 100, which DeepVariant rounds up.
        assert_eq!(Confidence::index(150, 201), Confidence::index(75, 100));
    }

    #[test]
    fn blocks_join_positions_of_like_quality() {
        let depths = [(40, 40), (41, 41), (30, 44), (20, 44), (20, 44), (39, 39), (39, 39), (39, 39)];
        let mut found = Vec::new();
        blocks(2, depths.into_iter(), b"NNACGTACNG", &mut found, |_| Ploidy::Diploid);
        let shape: Vec<_> = found
            .iter()
            .map(|b| (b.interval.start, b.interval.end, b.min_depth, b.confidence.quality, b.confidence.is_reference))
            .collect();
        // Positions 4 to 6 are likelier heterozygous, and 8 has no base.
        assert_eq!(shape[0], (2, 4, 40, 50, true));
        assert!(shape[1..4].iter().zip(4..).all(|(b, at)| (b.0, b.1, b.3, b.4) == (at, at + 1, 0, false)), "{shape:?}");
        assert_eq!(shape[4..], [(7, 8, 39, 50, true), (9, 10, 39, 50, true)]);
    }

    #[test]
    fn a_single_copy_is_the_reference_or_not() {
        let at = |reference, depth, ploidy| {
            let confidence = Confidence::of(reference, depth, ploidy);
            (confidence.quality, confidence.is_reference)
        };
        assert_eq!([at(0, 0, Ploidy::Diploid), at(0, 0, Ploidy::Haploid)], [(1, true), (3, true)]);
        assert_eq!([at(3, 3, Ploidy::Diploid), at(3, 3, Ploidy::Haploid)], [(9, true), (50, true)]);
        assert_eq!([at(12, 20, Ploidy::Diploid), at(12, 20, Ploidy::Haploid)], [(0, false), (50, true)]);
    }
}

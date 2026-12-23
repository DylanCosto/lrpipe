//! What DeepVariant's small model is told of a candidate, and which of its answers are kept.

use crate::alleles::{AlleleSet, CONTEXT, Candidate, Supports};
use crate::math::bounded_phred_below;

/// Values the model takes for a candidate and a set of its alternate alleles.
pub const FEATURES: usize = 4 * TALLIED + ALLELES + 2 * CONTEXT + 1;

/// Values of the reads: of all of them, and of those of no haplotype, the first and the second.
const TALLIED: usize = 12;

/// Values of the alleles.
const ALLELES: usize = 7;

/// The quality an answer needs to be kept, for substitutions and for the rest.
const MIN_QUALITY: f64 = 19.0;
const MIN_QUALITY_INDEL: f64 = 22.0;

/// The probability of an error a quality is capped at.
const MAX_CONFIDENCE: f64 = 1.0 - 1e-7;

/// The reads that show an allele, added up.
#[derive(Clone, Copy, Debug, Default)]
struct Tally {
    reads: u32,
    mapping_quality: u32,
    quality: u32,
    reverse: u32,
}

impl Tally {
    fn plus(self, other: Self) -> Self {
        Self {
            reads: self.reads + other.reads,
            mapping_quality: self.mapping_quality + other.mapping_quality,
            quality: self.quality + other.quality,
            reverse: self.reverse + other.reverse,
        }
    }

    /// Writes what the reads of the reference and of the alternate alleles add up to, among
    /// `depth` in all.
    fn write(reference: Self, alternate: Self, depth: u32, features: &mut Vec<f32>) {
        let per = |sum: u32, count: u32| sum.checked_div(count).unwrap_or(0);
        let both = reference.reads + alternate.reads;
        let values: [u32; TALLIED] = [
            reference.reads,
            alternate.reads,
            both,
            depth,
            per(100 * alternate.reads, depth),
            per(100 * alternate.reads, both),
            per(reference.mapping_quality, reference.reads),
            per(alternate.mapping_quality, alternate.reads),
            per(reference.quality, reference.reads),
            per(alternate.quality, alternate.reads),
            per(100 * reference.reverse, reference.reads),
            per(100 * alternate.reverse, alternate.reads),
        ];
        features.extend(values.map(|value| value as f32));
    }
}

/// The small model's view of a candidate's reads.
#[derive(Clone, Debug)]
pub struct Encoder<'a> {
    candidate: &'a Candidate,
    /// The reads of the reference and of each alternate allele, by their haplotype.
    tallies: Vec<[Tally; 3]>,
}

impl<'a> Encoder<'a> {
    /// Adds up the reads of `candidate`, whose haplotypes are `phases`: none if the partition was
    /// not phased.
    #[must_use]
    pub fn new(candidate: &'a Candidate, phases: Option<&[u8]>) -> Self {
        let mut tallies = vec![[Tally::default(); 3]; candidate.alternates.len() + 1];
        for support in &candidate.support {
            let allele = match support.allele {
                Supports::Reference => 0,
                Supports::Alternate(i) => usize::from(i) + 1,
                Supports::Other => continue,
            };
            let phase = phases.map_or(0, |phases| phases[support.read as usize]);
            let tally = &mut tallies[allele][usize::from(phase)];
            *tally = tally.plus(Tally {
                reads: 1,
                mapping_quality: u32::from(support.mapping_quality),
                quality: u32::from(support.quality),
                reverse: u32::from(support.reverse),
            });
        }
        Self { candidate, tallies }
    }

    /// Appends the [`FEATURES`] values for a set of the candidate's alternate alleles.
    pub fn write(&self, set: AlleleSet, features: &mut Vec<f32>) {
        let candidate = self.candidate;
        let depth = candidate.support.len() as u32;
        let alternate = |phase: usize| {
            set.alleles().map(|i| self.tallies[usize::from(i) + 1][phase]).fold(Tally::default(), Tally::plus)
        };
        let phases = [0, 1, 2].map(|phase| (self.tallies[0][phase], alternate(phase)));
        let whole =
            phases.into_iter().fold((Tally::default(), Tally::default()), |a, b| (a.0.plus(b.0), a.1.plus(b.1)));
        Tally::write(whole.0, whole.1, depth, features);

        let reference = candidate.reference.len();
        let lengths = || set.alleles().map(|i| candidate.alternates[usize::from(i)].len());
        let values: [usize; ALLELES] = [
            usize::from(candidate.is_substitution(set)),
            usize::from(lengths().all(|len| len > reference)),
            usize::from(lengths().all(|len| len < reference)),
            lengths().map(|len| len.saturating_sub(reference)).max().unwrap_or(0),
            lengths().map(|len| reference.saturating_sub(len)).max().unwrap_or(0),
            usize::from(candidate.alternates.len() > 1),
            usize::from(set.alleles().count() > 1),
        ];
        features.extend(values.map(|value| value as f32));

        // The positions that were not counted are 0.
        let before = CONTEXT - usize::from(candidate.context_before);
        let end = features.len() + 2 * CONTEXT + 1;
        features.resize(features.len() + before, 0.0);
        features.extend(candidate.context.iter().map(|&percentage| f32::from(percentage)));
        features.resize(end, 0.0);
        for (reference, alternate) in phases {
            Tally::write(reference, alternate, depth, features);
        }
    }
}

/// Whether the small model's `probabilities` for a set of alleles are sure enough to stand;
/// otherwise the main one decides.
#[must_use]
pub fn is_sure(candidate: &Candidate, set: AlleleSet, probabilities: &[f32; 3]) -> bool {
    let most = f64::from(probabilities.iter().copied().fold(0.0, f32::max));
    let min_quality = if candidate.is_substitution(set) { MIN_QUALITY } else { MIN_QUALITY_INDEL };
    bounded_phred_below(most, MAX_CONFIDENCE) >= min_quality
}

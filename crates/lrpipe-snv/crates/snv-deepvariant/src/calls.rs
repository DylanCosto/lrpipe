//! From the networks' answers about a candidate to a call: which of its alleles are worth
//! reporting, the genotype and how sure it is (the first half of DeepVariant's
//! `postprocess_variants`).

use crate::alleles::{AlleleSet, Candidate};
use crate::math::{bounded_log10, bounded_phred};
use crate::phasing::AllelePhases;
use crate::regions::Ploidy;

/// The quality one of several alternate alleles needs to be kept (`--multi_allelic_qual_filter`).
const MIN_QUALITY: f64 = 1.0;

/// The genotype quality below which a call of the reference is no call
/// (`--cnn_homref_call_min_gq`).
const MIN_REFERENCE_QUALITY: u8 = 20;

/// Which network an answer is from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// The small one, which is told a few numbers about the reads.
    Small,
    /// The main one, which is shown their pileup.
    Main,
}

impl Model {
    /// Its name in DeepVariant's `MID` field.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Small => "small_model",
            Self::Main => "deepvariant",
        }
    }
}

/// A network's answer about a set of a candidate's alternate alleles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Answer {
    /// The alleles.
    pub set: AlleleSet,
    /// The network.
    pub model: Model,
    /// The probabilities that none, one and both of the genotype's alleles are of the set.
    pub probabilities: [f64; 3],
}

impl Answer {
    /// The answer DeepVariant passes on when `model` puts out `probabilities`.
    #[must_use]
    pub fn new(set: AlleleSet, model: Model, probabilities: [f32; 3]) -> Self {
        let probabilities = match model {
            Model::Small => probabilities.map(f64::from),
            Model::Main => rounded(probabilities),
        };
        Self { set, model, probabilities }
    }

    /// The quality of there being an allele of the set at all.
    fn quality(&self) -> f64 {
        variant_quality(&self.probabilities)
    }
}

/// Probabilities to ten decimals, the lowest being what the others leave: `round_gls` of
/// `call_variants`, which rounds the network's numbers as `float` and what they leave as `double`.
fn rounded(probabilities: [f32; 3]) -> [f64; 3] {
    const SCALE: f64 = 1e10;
    let lowest = (1..3).fold(0, |lowest, i| if probabilities[i] < probabilities[lowest] { i } else { lowest });
    let mut rounded = probabilities.map(|p| {
        let scaled = (f64::from(p) * SCALE) as f32;
        f64::from((f64::from(scaled.round_ties_even()) / SCALE) as f32)
    });
    let others: f64 = (0..3).filter(|&i| i != lowest).map(|i| rounded[i]).sum();
    let left = ((1.0 - others) * SCALE).round_ties_even() / SCALE;
    rounded[lowest] = if left > 0.0 { left } else { 0.0 };
    rounded
}

/// The quality of a genotype not being 0/0, whose probability is the first, to seven decimals.
fn variant_quality(probabilities: &[f64]) -> f64 {
    let quality = bounded_phred(probabilities[1..].iter().sum::<f64>().min(1.0));
    // Python rounds the exact number, which scaling it would not.
    format!("{quality:.7}").parse().expect("a formatted number parses")
}

/// Whether a call is a variant.
///
/// DeepVariant's `LowQual`, for variants whose quality is below 1, is never given: the likeliest
/// genotype can only have an alternate allele if 0/0 has a probability of a half at most, which is
/// a quality of 3.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Filter {
    /// It is.
    Pass,
    /// It is of the reference.
    RefCall,
    /// It is of the reference, and not sure enough of it.
    NoCall,
}

impl Filter {
    /// Its name in a VCF.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::RefCall => "RefCall",
            Self::NoCall => "NoCall",
        }
    }

    /// The filter of a call that is sure enough.
    pub(crate) fn of(genotype: [u8; 2]) -> Self {
        if genotype == [0, 0] { Self::RefCall } else { Self::Pass }
    }
}

/// A candidate with its genotype.
#[derive(Clone, Debug, PartialEq)]
pub struct Call {
    /// Its first base.
    pub start: u32,
    /// The reference's bases from it on.
    pub reference: Vec<u8>,
    /// The alternate alleles.
    pub alternates: Vec<Vec<u8>>,
    /// The two alleles by number, the reference being 0: the first haplotype's first if they are
    /// `phased`, else the lower first.
    pub genotype: [u8; 2],
    /// Whether it is known which haplotype has which allele.
    pub phased: bool,
    /// The position its phase set is named after, 1-based, once that is known.
    pub phase_set: Option<u32>,
    /// How sure the genotype is.
    pub genotype_quality: u8,
    /// How sure it is that there is a variant.
    pub quality: f64,
    /// Whether it is a variant. The genotype of a `NoCall` is not reported.
    pub filter: Filter,
    /// The reads that count, whatever they show.
    pub depth: u32,
    /// The reads counted for the reference and for each alternate allele.
    pub allele_depths: Vec<u32>,
    /// The `log10` probabilities of the genotypes, in VCF's order: 0/0, 0/1, 1/1, 0/2, ...
    pub likelihoods: Vec<f64>,
    /// The network that answered about the candidate's first alternate allele.
    pub model: Model,
    /// Whether the partition's reads were phased.
    pub in_phased_partition: bool,
    /// Whether the candidates after it are phased with it while those before it are not.
    pub starts_block: bool,
}

impl Call {
    /// Calls `candidate`, which the genome has `ploidy` copies of, from the `answers` about every
    /// one of its sets of alleles ([`AlleleSet::all`]), in any order. `phases` tell how its alleles
    /// lie on the haplotypes, if the partition was phased.
    ///
    /// # Panics
    ///
    /// If there are no answers.
    #[must_use]
    pub fn new(candidate: &Candidate, ploidy: Ploidy, phases: Option<&AllelePhases>, answers: &mut [Answer]) -> Self {
        answers.sort_unstable_by_key(|answer| answer.set);
        let kept = kept_alleles(candidate.alternates.len(), answers);
        let mut probabilities = match &*answers {
            [only] => only.probabilities.to_vec(),
            answers => fused(&kept, answers),
        };
        if ploidy == Ploidy::Haploid {
            rule_out_heterozygotes(kept.len(), &mut probabilities);
        }
        let (best, genotype) = genotypes(kept.len()).enumerate().fold((0, [0; 2]), |best, (i, genotype)| {
            if probabilities[i] > probabilities[best.0] { (i, genotype) } else { best }
        });
        let genotype_quality = bounded_phred(probabilities[best]).round_ties_even() as u8;
        let quality = variant_quality(&probabilities);
        let mut filter = Filter::of(genotype);
        if filter == Filter::RefCall && genotype_quality < MIN_REFERENCE_QUALITY {
            filter = Filter::NoCall;
        }
        let haplotypes = phases.and_then(|phases| in_phase(genotype, phases));

        let alleles =
            std::iter::once(&candidate.reference).chain(kept.iter().map(|&i| &candidate.alternates[usize::from(i)]));
        let ending = shared_ending(alleles.clone().map(Vec::as_slice));
        let mut alleles = alleles.map(|allele| allele[..allele.len() - ending].to_vec());
        Self {
            start: candidate.start,
            reference: alleles.next().expect("the reference is the first"),
            alternates: alleles.collect(),
            genotype: haplotypes.unwrap_or(genotype),
            phased: haplotypes.is_some(),
            phase_set: None,
            genotype_quality,
            quality,
            filter,
            depth: candidate.depth,
            allele_depths: std::iter::once(0)
                .chain(kept.iter().map(|&i| usize::from(i) + 1))
                .map(|allele| candidate.allele_depths[allele])
                .collect(),
            likelihoods: probabilities.iter().map(|&p| bounded_log10(p)).collect(),
            model: answers[0].model,
            in_phased_partition: phases.is_some(),
            starts_block: phases.is_some_and(|phases| phases.starts_block),
        }
    }

    /// The base after its reference allele.
    #[must_use]
    pub fn end(&self) -> u32 {
        self.start + self.reference.len() as u32
    }
}

/// The genotypes of `alternates` alternate alleles, in VCF's order.
pub(crate) fn genotypes(alternates: usize) -> impl Iterator<Item = [u8; 2]> {
    (0..=alternates as u8).flat_map(|second| (0..=second).map(move |first| [first, second]))
}

/// The alternate alleles, of `count`, that are likely enough to be there: at least the likeliest.
fn kept_alleles(count: usize, answers: &[Answer]) -> Vec<u8> {
    if count == 1 {
        return vec![0];
    }
    let single = |i: u8| answers.iter().find(|answer| answer.set.alleles().eq([i])).map_or(0.0, Answer::quality);
    let qualities: Vec<f64> = (0..count as u8).map(single).collect();
    let mut kept: Vec<u8> = (0..count as u8).filter(|&i| qualities[usize::from(i)] >= MIN_QUALITY).collect();
    if kept.is_empty() {
        let likeliest = (1..count).fold(0, |best, i| if qualities[i] > qualities[best] { i } else { best });
        kept.push(likeliest as u8);
    }
    kept
}

/// The probabilities of the genotypes of the `kept` alleles: for each, the product of what every
/// answer about them alone says of it.
fn fused(kept: &[u8], answers: &[Answer]) -> Vec<f64> {
    let usable: Vec<&Answer> =
        answers.iter().filter(|answer| answer.set.alleles().all(|allele| kept.contains(&allele))).collect();
    let mut products: Vec<f64> = genotypes(kept.len())
        .map(|genotype| {
            let shown = |answer: &Answer| {
                genotype
                    .iter()
                    .filter(|&&allele| allele > 0 && answer.set.contains(kept[usize::from(allele) - 1]))
                    .count()
            };
            usable.iter().map(|answer| answer.probabilities[shown(answer)]).product()
        })
        .collect();
    if products.iter().sum::<f64>() == 0.0 {
        products.fill(1.0);
    }
    let sum: f64 = products.iter().sum();
    products.iter_mut().for_each(|p| *p /= sum);
    products
}

/// Gives the genotypes with two different alleles, of `alternates` alternate ones, no probability,
/// and the others what they had.
fn rule_out_heterozygotes(alternates: usize, probabilities: &mut [f64]) {
    for (p, [first, second]) in probabilities.iter_mut().zip(genotypes(alternates)) {
        if first != second {
            *p = 0.0;
        }
    }
    let sum: f64 = probabilities.iter().sum();
    if sum > 0.0 {
        probabilities.iter_mut().for_each(|p| *p /= sum);
    }
}

/// The alleles of `genotype` in the order of the haplotypes, if each is on its own.
fn in_phase(genotype: [u8; 2], phases: &AllelePhases) -> Option<[u8; 2]> {
    // The phases are of all the candidate's alleles, those that were not kept too: DeepVariant
    // looks up the kept ones' numbers among them.
    match genotype.map(|allele| phases.phases[usize::from(allele)]) {
        [1, 2] => Some(genotype),
        [2, 1] => Some([genotype[1], genotype[0]]),
        _ => None,
    }
}

/// How many bases at their ends the alleles have in common, one base of each being left.
fn shared_ending<'a>(alleles: impl Iterator<Item = &'a [u8]> + Clone) -> usize {
    let shortest = alleles.clone().map(<[u8]>::len).min().unwrap_or(0);
    let same = |back: &usize| {
        let mut bases = alleles.clone().map(|allele| allele[allele.len() - back]);
        let first = bases.next();
        bases.all(|base| Some(base) == first)
    };
    (1..shortest).take_while(same).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What DeepVariant's `round_gls` makes of three outputs of the main network.
    #[test]
    fn the_lowest_probability_is_what_the_others_leave() {
        let rows = [
            ([0x3e14e963, 0x3e59682b, 0x3f246b9c], [0.1454215795, 0.21231143176555634, 0.6422669887542725]),
            ([0x3f1c8469, 0x3b1ae216, 0x3ec5c168], [0.6113954186439514, 0.0023633838, 0.38624119758605957]),
            ([0x3f524b1b, 0x3e367ac4, 0x39b1a86a], [0.8214585185050964, 0.17820268869400024, 0.0003387928]),
        ];
        for (network, passed_on) in rows {
            assert_eq!(rounded(network.map(f32::from_bits)), passed_on);
        }
    }

    fn alleles(alleles: &[&str]) -> usize {
        shared_ending(alleles.iter().map(|allele| allele.as_bytes()))
    }

    #[test]
    fn alleles_keep_a_base() {
        assert_eq!(alleles(&["ACC", "GCC"]), 2);
        assert_eq!(alleles(&["CACA", "CA"]), 1);
        assert_eq!(alleles(&["A", "C"]), 0);
        assert_eq!(alleles(&["ATT", "AT", "GTT"]), 1);
    }

    #[test]
    fn a_single_copy_has_one_allele() {
        let mut probabilities = [0.125, 0.5, 0.125, 0.0, 0.125, 0.125];
        rule_out_heterozygotes(2, &mut probabilities);
        assert_eq!(probabilities, [1.0 / 3.0, 0.0, 1.0 / 3.0, 0.0, 0.0, 1.0 / 3.0]);
        let mut heterozygous = [0.0, 1.0, 0.0];
        rule_out_heterozygotes(1, &mut heterozygous);
        assert_eq!(heterozygous, [0.0; 3]);
    }

    #[test]
    fn haplotypes_order_the_alleles() {
        let phases = |phases: &[u8]| AllelePhases { phases: phases.to_vec(), starts_block: false };
        assert_eq!(in_phase([0, 1], &phases(&[2, 1])), Some([1, 0]));
        assert_eq!(in_phase([1, 2], &phases(&[0, 1, 2])), Some([1, 2]));
        assert_eq!(in_phase([1, 1], &phases(&[2, 1])), None);
        assert_eq!(in_phase([0, 1], &phases(&[0, 1])), None);
    }
}

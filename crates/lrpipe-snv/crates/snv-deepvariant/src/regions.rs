//! Which stretches of the genome are called, and the partitions they are called in.

use std::collections::{HashMap, HashSet};

/// The bases a partition holds: DeepVariant's `--partition_size` for PacBio reads.
pub const PARTITION_SIZE: u32 = 25_000;

/// A stretch of a contig, 0-based and half-open.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Interval {
    /// The first base.
    pub start: u32,
    /// The base after the last.
    pub end: u32,
}

impl Interval {
    /// The bases it holds.
    #[must_use]
    pub fn len(self) -> usize {
        (self.end - self.start) as usize
    }

    /// Whether it holds none.
    #[must_use]
    pub fn is_empty(self) -> bool {
        self.end <= self.start
    }

    /// The interval with a fifth of its length more on either side, within a contig of `contig_len`
    /// bases: DeepVariant looks for the variants that phase a partition's reads this far around it.
    #[must_use]
    pub fn padded(self, contig_len: u32) -> Self {
        let padding = (u64::from(self.end - self.start) * 20 / 100) as u32;
        Self { start: self.start.saturating_sub(padding), end: contig_len.min(self.end.saturating_add(padding)) }
    }
}

/// How many copies of a base a genome has.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ploidy {
    /// One, as of most of a man's X and Y chromosomes: no genotype there has two alleles.
    Haploid,
    /// Two.
    Diploid,
}

/// Contigs of the human references DeepVariant leaves out (decoys, alternate loci, unplaced contigs
/// and the like), one name per line.
const EXCLUDED_CONTIGS: &str = include_str!("excluded_contigs.txt");

/// A contig of the reference and the stretches of it that are called.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CalledContig {
    /// Its name.
    pub name: String,
    /// Its length.
    pub len: u32,
    /// What is called of it: ascending, neither overlapping nor touching.
    pub intervals: Vec<Interval>,
    /// For a contig the genome has one copy of, the stretches it has two of all the same: the
    /// pseudoautosomal regions of a man's X and Y chromosomes.
    pub haploid_but: Option<Vec<Interval>>,
}

impl CalledContig {
    /// The partitions of its intervals, in order.
    pub fn partitions(&self) -> impl Iterator<Item = Interval> + '_ {
        self.intervals.iter().flat_map(|interval| {
            (interval.start..interval.end)
                .step_by(PARTITION_SIZE as usize)
                .map(|start| Interval { start, end: interval.end.min(start + PARTITION_SIZE) })
        })
    }

    /// The copies of the base at `position`.
    #[must_use]
    pub fn ploidy(&self, position: u32) -> Ploidy {
        match &self.haploid_but {
            Some(diploid) if !diploid.iter().any(|d| (d.start..d.end).contains(&position)) => Ploidy::Haploid,
            _ => Ploidy::Diploid,
        }
    }
}

/// The share of the reference's bases that have to be in contigs the reads' header names too.
const MIN_SHARED: f64 = 0.9;

/// The reads were aligned to another reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
#[error(
    "only {shared} of the reference's {reference} bases are in contigs that the reads' header names with the same length"
)]
pub struct ReferenceMismatch {
    /// The bases of the reference, without the contigs DeepVariant leaves out.
    pub reference: u64,
    /// Those in contigs both have.
    pub shared: u64,
}

/// Whether DeepVariant leaves out the contig called `name` wherever it is asked to call.
#[must_use]
pub fn is_excluded(name: &str) -> bool {
    EXCLUDED_CONTIGS.lines().any(|excluded| excluded == name)
}

/// The contigs to call: those of the `reference` that the reads' header names too (with the same
/// length), without the ones DeepVariant leaves out, cut to `regions` if there are any.
///
/// `regions` name a contig and a stretch of it; one that names no called contig adds nothing.
///
/// # Errors
///
/// If too little of the reference is in contigs the two share.
pub fn called_contigs<'a>(
    reference: impl IntoIterator<Item = (&'a str, u32)>,
    reads: &HashMap<&str, u32>,
    regions: Option<&[(String, Interval)]>,
) -> Result<Vec<CalledContig>, ReferenceMismatch> {
    let excluded: HashSet<&str> = EXCLUDED_CONTIGS.lines().collect();
    let mut contigs: Vec<(&str, u32)> = reference.into_iter().filter(|(name, _)| !excluded.contains(name)).collect();
    let bases = |contigs: &[(&str, u32)]| contigs.iter().map(|&(_, len)| u64::from(len)).sum::<u64>();
    let whole = bases(&contigs);
    contigs.retain(|(name, len)| reads.get(name) == Some(len));
    let shared = bases(&contigs);
    if contigs.is_empty() || (shared as f64) < MIN_SHARED * whole as f64 {
        return Err(ReferenceMismatch { reference: whole, shared });
    }
    let contigs = contigs
        .into_iter()
        .map(|(name, len)| {
            let mut intervals = match regions {
                None => vec![Interval { start: 0, end: len }],
                Some(regions) => regions
                    .iter()
                    .filter(|(contig, _)| contig == name)
                    .map(|(_, interval)| Interval { start: interval.start, end: interval.end.min(len) })
                    .filter(|interval| !interval.is_empty())
                    .collect(),
            };
            merge(&mut intervals);
            CalledContig { name: name.to_owned(), len, intervals, haploid_but: None }
        })
        .filter(|contig| !contig.intervals.is_empty())
        .collect();
    Ok(contigs)
}

/// Sorts `intervals` and joins those that overlap or touch.
fn merge(intervals: &mut Vec<Interval>) {
    intervals.sort_unstable();
    let mut merged: Vec<Interval> = Vec::with_capacity(intervals.len());
    for &interval in intervals.iter() {
        match merged.last_mut() {
            Some(last) if interval.start <= last.end => last.end = last.end.max(interval.end),
            _ => merged.push(interval),
        }
    }
    *intervals = merged;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn interval(start: u32, end: u32) -> Interval {
        Interval { start, end }
    }

    #[test]
    fn regions_are_merged_clipped_and_partitioned_from_their_starts() {
        let reads = HashMap::from([("chr1", 100_000), ("chr2", 60_000), ("chr3", 5)]);
        let regions = [
            ("chr2".to_owned(), interval(30_000, 90_000)),
            ("chr1".to_owned(), interval(10, 20)),
            ("chr1".to_owned(), interval(5, 10)),
            ("chr1".to_owned(), interval(15, 18)),
            ("chr9".to_owned(), interval(0, 9)),
        ];
        let reference = [("chr1", 100_000), ("chr2", 60_000), ("chr3", 6), ("chrEBV", 900_000)];
        let called = called_contigs(reference, &reads, Some(&regions)).expect("the same reference");
        assert_eq!(called.len(), 2, "chr3's length differs");
        assert_eq!(called[0].intervals, [interval(5, 20)]);
        assert_eq!(called[1].partitions().collect::<Vec<_>>(), [interval(30_000, 55_000), interval(55_000, 60_000)]);
        let called = called_contigs(reference, &reads, None).expect("the same reference");
        assert_eq!(called.len(), 2, "nothing is called of the excluded ones");
    }

    #[test]
    fn reads_of_another_reference_are_refused() {
        let reads = HashMap::from([("chr1", 80), ("chr2", 10)]);
        assert!(called_contigs([("chr1", 80), ("chr2", 10), ("chr3", 10)], &reads, None).is_ok());
        let mismatch = called_contigs([("chr1", 80), ("chr2", 11), ("chr3", 10)], &reads, None);
        assert_eq!(mismatch, Err(ReferenceMismatch { reference: 101, shared: 80 }));
    }

    #[test]
    fn a_haploid_contig_is_diploid_where_said() {
        let contigs = called_contigs([("chrX", 100)], &HashMap::from([("chrX", 100)]), None);
        let mut contig = contigs.expect("the same reference").remove(0);
        assert_eq!(contig.ploidy(50), Ploidy::Diploid);
        contig.haploid_but = Some(vec![interval(0, 10), interval(90, 100)]);
        assert_eq!([9, 10, 89, 90].map(|position| contig.ploidy(position)), {
            use Ploidy::{Diploid, Haploid};
            [Diploid, Haploid, Haploid, Diploid]
        });
    }

    #[test]
    fn padding_is_a_fifth_of_the_partition_within_the_contig() {
        assert_eq!(interval(0, 25_000).padded(1_000_000), interval(0, 30_000));
        assert_eq!(interval(25_000, 50_000).padded(52_000), interval(20_000, 52_000));
        assert_eq!(interval(100, 107).padded(1_000), interval(99, 108));
    }
}

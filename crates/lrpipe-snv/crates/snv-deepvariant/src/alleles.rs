//! What the reads show at each position of a partition (DeepVariant's `AlleleCounter`), and the
//! positions where enough of them agree on something other than the reference: the candidates
//! (its `VariantCaller`).

use crate::reads::{OpKind, PartitionReads, Read};
use crate::regions::Interval;

/// The base quality below which what a read shows is not counted.
const MIN_BASE_QUALITY: u8 = 10;

/// The aligned bases that are compared with the reference's at once: most stretches of so many have
/// no other base.
const STRETCH: usize = 32;

/// Reads that must agree on an allele.
const MIN_COUNT: u32 = 2;

/// The share of the reads that must agree on a substitution, and on an insertion or deletion of
/// one base. DeepVariant keeps these as `float` and compares them as `double`.
const MIN_FRACTION: f64 = 0.12_f32 as f64;

/// The share of the reads that must agree on a longer insertion or deletion.
const MIN_FRACTION_LONG_INDEL: f64 = 0.05_f32 as f64;

/// Positions on either side of a candidate whose allele fractions the small model sees.
pub const CONTEXT: usize = 25;

/// What a read shows at a position, in DeepVariant's order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    /// The reference base.
    Reference,
    /// Another base.
    Substitution,
    /// Bases inserted after it.
    Insertion,
    /// Bases deleted after it.
    Deletion,
    /// The alignment starts after it or ends with it, and the read's other bases are clipped.
    SoftClip,
}

/// One read's allele at one position.
#[derive(Clone, Copy, Debug)]
struct Observed {
    /// The position, from the counted interval's start.
    at: u32,
    /// The read, by its place in the partition's.
    read: u32,
    /// Where the bases inserted or clipped are in the read, or those deleted in the contig.
    from: u32,
    /// How many those are; 0 for a substitution or the reference.
    len: u32,
    /// The read's base at the position (the reference's where the read starts after it).
    base: u8,
    kind: Kind,
    low_quality: bool,
    /// The mean quality of its bases.
    quality: u8,
}

impl Observed {
    /// The bases it inserts, deletes or clips.
    fn bases<'a>(&self, reads: &PartitionReads<'a>, contig: &'a [u8]) -> &'a [u8] {
        let (from, to) = (self.from as usize, (self.from + self.len) as usize);
        match self.kind {
            Kind::Deletion => &contig[from..to],
            _ => &reads.get(self.read as usize).seq[from..to],
        }
    }
}

/// Which allele a read supports at a candidate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Supports {
    /// The reference.
    Reference,
    /// The candidate's alternate allele of this number, from 0.
    Alternate(u8),
    /// Something else, which too few reads show for it to be an allele.
    Other,
}

/// One of a candidate's alternate alleles, or two together: what a network is asked about, the
/// others being left out. Sets are ordered as DeepVariant orders the lists of their numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct AlleleSet {
    first: u8,
    second: Option<u8>,
}

impl AlleleSet {
    /// The sets of a candidate with `alternates` alternate alleles: each allele, then each pair.
    pub fn all(alternates: usize) -> impl Iterator<Item = Self> {
        let count = alternates as u8;
        let pairs = (0..count).flat_map(move |first| (first + 1..count).map(move |second| (first, Some(second))));
        (0..count).map(|first| (first, None)).chain(pairs).map(|(first, second)| Self { first, second })
    }

    /// The numbers of its alleles, ascending.
    pub fn alleles(self) -> impl Iterator<Item = u8> + Clone {
        std::iter::once(self.first).chain(self.second)
    }

    /// Whether alternate allele `i` is one of its.
    #[must_use]
    pub fn contains(self, i: u8) -> bool {
        self.first == i || self.second == Some(i)
    }
}

/// A read at a candidate.
#[derive(Clone, Copy, Debug)]
pub struct Support {
    /// The read, by its place in the partition's reads.
    pub read: u32,
    /// The allele it shows.
    pub allele: Supports,
    /// Whether the allele's bases are of too low quality for it to count.
    pub low_quality: bool,
    /// The mean quality of the allele's bases.
    pub quality: u8,
    /// The read's mapping quality.
    pub mapping_quality: u8,
    /// Whether the read is on the reverse strand.
    pub reverse: bool,
}

/// A position where reads may differ from the reference, before any model has looked at it.
#[derive(Clone, Debug)]
pub struct Candidate {
    /// Its first base.
    pub start: u32,
    /// The reference's bases from it on: more than one if an allele deletes some.
    pub reference: Vec<u8>,
    /// The alternate alleles, sorted, written against the whole of `reference`.
    pub alternates: Vec<Vec<u8>>,
    /// The reads that count, whatever they show.
    pub depth: u32,
    /// The reads counted for the reference and for each alternate allele.
    pub allele_depths: Vec<u32>,
    /// Every read there, each once.
    pub support: Vec<Support>,
    /// How many of the [`CONTEXT`] positions before it were counted.
    pub context_before: u8,
    /// The percentage of reads that show something other than the reference at each position from
    /// `context_before` before it to [`CONTEXT`] after it.
    pub context: Vec<u8>,
}

impl Candidate {
    /// The base after its reference allele.
    #[must_use]
    pub fn end(&self) -> u32 {
        self.start + self.reference.len() as u32
    }

    /// Whether the alleles of `set` replace one base by another.
    #[must_use]
    pub fn is_substitution(&self, set: AlleleSet) -> bool {
        self.reference.len() == 1 && set.alleles().all(|i| self.alternates[usize::from(i)].len() == 1)
    }
}

/// The reads counted at every position of an interval.
#[derive(Debug, Default)]
pub struct AlleleCounts {
    start: u32,
    /// Reads that show the reference base, and well.
    reference: Vec<u16>,
    /// Reads that show something else, and well.
    alternate: Vec<u16>,
    /// Reads whose alleles DeepVariant keeps one by one: those that show something else, well or
    /// not, and at candidates every read.
    kept: Vec<u16>,
    /// The alleles other than the reference, by position and then in the reads' order.
    observed: Vec<Observed>,
    /// Where each position's start in `observed`.
    first: Vec<u32>,
    /// `observed` before it is in order.
    unsorted: Vec<Observed>,
    /// Whether a read can have two alleles at one position, of which the last counts: when
    /// alignments share a name, and where an insertion that cannot be used precedes a deletion.
    repeated: bool,
    seen: Seen,
}

/// Tells the first time a read is met at a position.
#[derive(Debug, Default)]
struct Seen {
    at: Vec<u32>,
    now: u32,
}

impl Seen {
    /// Starts a position with `reads` reads.
    fn start(&mut self, reads: usize) {
        if self.at.len() < reads || self.now == u32::MAX {
            self.at.clear();
            self.at.resize(reads, 0);
            self.now = 0;
        }
        self.now += 1;
    }

    /// Whether `read` is met for the first time since.
    fn is_first(&mut self, read: usize) -> bool {
        std::mem::replace(&mut self.at[read], self.now) != self.now
    }
}

/// Whether a base is one alleles are made of.
pub(crate) fn is_canonical(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

impl AlleleCounts {
    /// Counts what `reads` show at each position of `interval` of a contig whose bases are
    /// `contig`, in upper case.
    pub fn count(&mut self, interval: Interval, reads: &PartitionReads<'_>, contig: &[u8]) {
        let len = interval.len();
        self.start = interval.start;
        for counts in [&mut self.reference, &mut self.alternate, &mut self.kept] {
            counts.clear();
            counts.resize(len, 0);
        }
        self.unsorted.clear();
        self.repeated = reads.has_shared_names();
        for (i, read) in reads.iter().enumerate() {
            self.add(i as u32, read, interval, contig);
        }
        self.sort();
        self.tally(reads);
    }

    /// Adds one read's alleles.
    fn add(&mut self, id: u32, read: Read<'_>, interval: Interval, contig: &[u8]) {
        let (start, end) = (i64::from(interval.start), i64::from(interval.end));
        let (mut at, mut offset) = (i64::from(read.start), 0_usize);
        for (i, op) in read.ops.iter().enumerate() {
            if at > end {
                break;
            }
            let len = op.len as usize;
            match op.kind {
                OpKind::Match => {
                    let from = (start - at).clamp(0, len as i64) as usize;
                    let mut to = (end - at).clamp(0, len as i64) as usize;
                    if to == len && len > 0 && next_shows_an_allele(read, i, at + len as i64, offset + len, contig) {
                        // What follows the last base stands for it.
                        to -= 1;
                    }
                    if from < to {
                        self.add_matches(id, read, (at + from as i64) as u32, offset + from, to - from, contig);
                    }
                    at += len as i64;
                    offset += len;
                }
                OpKind::Insertion | OpKind::Deletion | OpKind::SoftClip => {
                    let after =
                        if op.kind == OpKind::Deletion { (at + len as i64, offset) } else { (at, offset + len) };
                    // Of an insertion and a deletion at one position, the last stands for both.
                    let next_is_here = after.0 == at && next_shows_an_allele(read, i, after.0, after.1, contig);
                    match indel(read, op.kind, at, offset, len, contig) {
                        Some(allele) if (start..end).contains(&(at - 1)) && !next_is_here => {
                            self.unsorted.push(Observed { at: (at - 1 - start) as u32, read: id, ..allele });
                        }
                        Some(_) => {}
                        None => self.repeated |= next_is_here,
                    }
                    (at, offset) = after;
                }
                OpKind::Skip | OpKind::Pad => at += len as i64,
                OpKind::HardClip => {}
            }
        }
    }

    /// Adds `len` aligned bases from `position` and the read's `offset` on.
    fn add_matches(&mut self, id: u32, read: Read<'_>, position: u32, offset: usize, len: usize, contig: &[u8]) {
        let first = (position - self.start) as usize;
        let bases = &read.seq[offset..offset + len];
        let qualities = &read.qual[offset..offset + len];
        let reference = &contig[position as usize..position as usize + len];
        let counts = &mut self.reference[first..first + len];
        for (((count, &base), &quality), &expected) in counts.iter_mut().zip(bases).zip(qualities).zip(reference) {
            *count += u16::from(base == expected && quality >= MIN_BASE_QUALITY && is_canonical(base));
        }
        let mut add_substitutions = |from: usize, bases: &[u8], reference: &[u8]| {
            for (i, (&base, &expected)) in (from..).zip(bases.iter().zip(reference)) {
                if base != expected && is_canonical(base) {
                    self.unsorted.push(Observed {
                        at: (first + i) as u32,
                        read: id,
                        from: 0,
                        len: 0,
                        base,
                        kind: Kind::Substitution,
                        low_quality: qualities[i] < MIN_BASE_QUALITY,
                        quality: qualities[i],
                    });
                }
            }
        };
        let ((stretches, last), (expected, last_expected)) =
            (bases.as_chunks::<STRETCH>(), reference.as_chunks::<STRETCH>());
        for (n, (bases, expected)) in stretches.iter().zip(expected).enumerate() {
            if bases != expected {
                add_substitutions(n * STRETCH, bases, expected);
            }
        }
        add_substitutions(len - last.len(), last, last_expected);
    }

    /// Orders the alleles by position, keeping the reads' order at each.
    fn sort(&mut self) {
        let len = self.reference.len();
        self.first.clear();
        self.first.resize(len + 1, 0);
        // Each position's end first, then, taken from the back, its start.
        for allele in &self.unsorted {
            self.first[allele.at as usize] += 1;
        }
        let mut sum = 0;
        for first in &mut self.first {
            sum += *first;
            *first = sum;
        }
        self.observed.clear();
        self.observed.extend_from_slice(&self.unsorted);
        for allele in self.unsorted.iter().rev() {
            let place = &mut self.first[allele.at as usize];
            *place -= 1;
            self.observed[*place as usize] = *allele;
        }
    }

    /// The alleles other than the reference at position `at`.
    fn observed_at(&self, at: u32) -> &[Observed] {
        &self.observed[self.first[at as usize] as usize..self.first[at as usize + 1] as usize]
    }

    /// Counts the alleles at each position.
    fn tally(&mut self, reads: &PartitionReads<'_>) {
        for at in 0..self.kept.len() {
            if self.repeated && self.first[at + 1] - self.first[at] > 1 {
                self.seen.start(reads.len());
            }
            let several = self.repeated && self.first[at + 1] - self.first[at] > 1;
            for allele in self.observed[self.first[at] as usize..self.first[at + 1] as usize].iter().rev() {
                if !several || self.seen.is_first(reads.last_named(allele.read as usize)) {
                    self.kept[at] += 1;
                    self.alternate[at] += u16::from(!allele.low_quality);
                }
            }
        }
    }

    /// For each position, the reads that show the reference base, and those that show anything,
    /// of enough quality.
    pub fn depths(&self) -> impl ExactSizeIterator<Item = (u32, u32)> + '_ {
        self.reference.iter().zip(&self.alternate).map(|(&r, &a)| (u32::from(r), u32::from(r) + u32::from(a)))
    }

    /// Finds the candidates.
    ///
    /// DeepVariant counts twice. The first count finds the positions; the second also keeps each
    /// read that shows the reference at them, and calls them from that. The two differ only where
    /// alignments that share a name meet.
    pub fn candidates(&mut self, reads: &PartitionReads<'_>, contig: &[u8]) -> Vec<Candidate> {
        let positions = self.candidate_positions(reads, contig);
        let at_candidates = self.reads_at(&positions, reads, contig);
        for (&at, here) in positions.iter().zip(&at_candidates) {
            self.kept[at as usize] = here.len() as u16;
            self.alternate[at as usize] =
                here.iter().filter(|a| a.kind != Kind::Reference && !a.low_quality).count() as u16;
        }
        positions.iter().zip(&at_candidates).filter_map(|(&at, here)| self.candidate(at, here, reads, contig)).collect()
    }

    /// The positions where enough reads agree on an allele, from the interval's start.
    fn candidate_positions(&mut self, reads: &PartitionReads<'_>, contig: &[u8]) -> Vec<u32> {
        let (mut positions, mut here) = (Vec::new(), Vec::new());
        for at in 0..self.kept.len() as u32 {
            let i = at as usize;
            if u32::from(self.alternate[i]) < MIN_COUNT || !is_canonical(contig[self.start as usize + i]) {
                continue;
            }
            here.clear();
            here.extend_from_slice(self.observed_at(at));
            self.keep_last(&mut here, reads);
            if !self.alleles(at, &here, reads, contig).is_empty() {
                positions.push(at);
            }
        }
        positions
    }

    /// Leaves only the last of the alleles a read's name has.
    fn keep_last(&mut self, here: &mut Vec<Observed>, reads: &PartitionReads<'_>) {
        if self.repeated && here.len() > 1 {
            self.seen.start(reads.len());
            here.reverse();
            here.retain(|allele| self.seen.is_first(reads.last_named(allele.read as usize)));
            here.reverse();
        }
    }

    /// Every read's allele at each of `positions` (ascending), the reference included.
    fn reads_at(&mut self, positions: &[u32], reads: &PartitionReads<'_>, contig: &[u8]) -> Vec<Vec<Observed>> {
        let start = self.start;
        let mut at_positions: Vec<Vec<Observed>> =
            positions.iter().map(|&at| Vec::with_capacity(usize::from(self.reference[at as usize]) + 8)).collect();
        for (id, read) in reads.iter().enumerate() {
            let mut next = positions.partition_point(|&p| start + p < read.start);
            let (mut at, mut offset) = (read.start, 0_usize);
            for (i, op) in read.ops.iter().enumerate() {
                if next == positions.len() {
                    break;
                }
                let len = op.len as usize;
                match op.kind {
                    OpKind::Match => {
                        let end = at + op.len;
                        while let Some(position) = positions.get(next).map(|&p| start + p).filter(|&p| p < end) {
                            next += 1;
                            if position < at {
                                continue;
                            }
                            let from = offset + (position - at) as usize;
                            let base = read.seq[from];
                            let replaced = || {
                                position + 1 == end
                                    && next_shows_an_allele(read, i, i64::from(end), offset + len, contig)
                            };
                            if base == contig[position as usize] && is_canonical(base) && !replaced() {
                                at_positions[next - 1].push(Observed {
                                    at: position - start,
                                    read: id as u32,
                                    from: 0,
                                    len: 0,
                                    base,
                                    kind: Kind::Reference,
                                    low_quality: read.qual[from] < MIN_BASE_QUALITY,
                                    quality: read.qual[from],
                                });
                            }
                        }
                        at = end;
                        offset += len;
                    }
                    OpKind::Insertion | OpKind::SoftClip => offset += len,
                    OpKind::Deletion | OpKind::Skip | OpKind::Pad => at += op.len,
                    OpKind::HardClip => {}
                }
            }
        }
        for (&at, here) in positions.iter().zip(&mut at_positions) {
            here.extend_from_slice(self.observed_at(at));
            if self.repeated {
                // Stable: an alignment's reference base comes before an allele that follows it.
                here.sort_by_key(|allele| allele.read);
                self.keep_last(here, reads);
            }
        }
        at_positions
    }

    /// The alleles that enough of the reads at `at` show, by their bases and then their kind.
    fn alleles(&self, at: u32, here: &[Observed], reads: &PartitionReads<'_>, contig: &[u8]) -> Vec<Allele> {
        let depth = u32::from(self.reference[at as usize]) + u32::from(self.alternate[at as usize]);
        let mut alleles: Vec<Allele> = Vec::new();
        for shown in here.iter().filter(|a| !a.low_quality && !matches!(a.kind, Kind::Reference | Kind::SoftClip)) {
            let bases = shown.bases(reads, contig);
            match alleles.iter_mut().find(|a| a.is(shown, bases)) {
                Some(same) => same.count += 1,
                None => alleles.push(Allele { kind: shown.kind, bases: [&[shown.base], bases].concat(), count: 1 }),
            }
        }
        alleles.retain(|allele| allele.is_good(depth));
        alleles
    }

    /// Calls the position `at` from the alleles of the reads there.
    fn candidate(&self, at: u32, here: &[Observed], reads: &PartitionReads<'_>, contig: &[u8]) -> Option<Candidate> {
        let alleles = self.alleles(at, here, reads, contig);
        if alleles.is_empty() {
            return None;
        }
        let (i, start) = (at as usize, self.start + at);
        // The longest deletion's bases, after the position's own.
        let deleted = alleles.iter().filter(|a| a.kind == Kind::Deletion).map(|a| a.bases.len() - 1).max();
        let reference = contig[start as usize..=start as usize + deleted.unwrap_or(0)].to_vec();
        let mut alternates: Vec<(Vec<u8>, &Allele)> =
            alleles.iter().map(|allele| (allele.written_against(&reference), allele)).collect();
        alternates.sort_unstable_by(|a, b| a.0.cmp(&b.0));

        let mut allele_depths = vec![u32::from(self.reference[i])];
        allele_depths.extend(alternates.iter().map(|(_, allele)| allele.count));
        let support = here
            .iter()
            .map(|shown| {
                let read = reads.get(shown.read as usize);
                let allele = if shown.kind == Kind::Reference {
                    Supports::Reference
                } else {
                    let bases = shown.bases(reads, contig);
                    let same = alternates.iter().position(|(_, allele)| allele.is(shown, bases));
                    same.map_or(Supports::Other, |i| Supports::Alternate(i as u8))
                };
                Support {
                    read: reads.last_named(shown.read as usize) as u32,
                    allele,
                    low_quality: shown.low_quality,
                    quality: shown.quality,
                    mapping_quality: read.mapping_quality,
                    reverse: read.reverse,
                }
            })
            .collect();
        let before = i.min(CONTEXT);
        let context = (i - before..self.kept.len().min(i + CONTEXT + 1))
            .map(|j| {
                let kept = u32::from(self.kept[j]);
                (100 * kept).checked_div(kept + u32::from(self.reference[j])).unwrap_or(0) as u8
            })
            .collect();
        Some(Candidate {
            start,
            reference,
            depth: u32::from(self.reference[i]) + u32::from(self.alternate[i]),
            alternates: alternates.into_iter().map(|(bases, _)| bases).collect(),
            allele_depths,
            support,
            context_before: before as u8,
            context,
        })
    }
}

/// The allele that the operation `kind` over `len` bases shows at the position before `at`, the
/// read's next base being that at `offset`; or nothing if one of its bases, or the one before it,
/// is not A, C, G or T.
fn indel(read: Read<'_>, kind: OpKind, at: i64, offset: usize, len: usize, contig: &[u8]) -> Option<Observed> {
    let base = match offset.checked_sub(1) {
        Some(before) => read.seq[before],
        None => *contig.get(usize::try_from(at - 1).ok()?)?,
    };
    let (kind, from, bases, quality, low_quality) = if kind == OpKind::Deletion {
        let from = usize::try_from(at).ok()?;
        (Kind::Deletion, from, contig.get(from..from + len)?, *read.qual.get(offset.saturating_sub(1))?, false)
    } else {
        let sum: u32 = read.qual[offset..offset + len].iter().map(|&q| u32::from(q)).sum();
        let kind = if kind == OpKind::Insertion { Kind::Insertion } else { Kind::SoftClip };
        let mean = (sum / (len as u32).max(1)) as u8;
        (kind, offset, &read.seq[offset..offset + len], mean, sum < u32::from(MIN_BASE_QUALITY) * len as u32)
    };
    (is_canonical(base) && bases.iter().all(|&base| is_canonical(base))).then_some(Observed {
        at: 0,
        read: 0,
        from: from as u32,
        len: len as u32,
        base,
        kind,
        low_quality,
        quality,
    })
}

/// Whether what follows operation `i`, from `(at, offset)` on, shows an allele at the position
/// before `at`: an insertion, deletion or clip with bases that can be used.
fn next_shows_an_allele(read: Read<'_>, i: usize, at: i64, offset: usize, contig: &[u8]) -> bool {
    read.ops[i + 1..].iter().find(|op| op.kind != OpKind::HardClip).is_some_and(|op| {
        matches!(op.kind, OpKind::Insertion | OpKind::Deletion | OpKind::SoftClip)
            && indel(read, op.kind, at, offset, op.len as usize, contig).is_some()
    })
}

/// An allele and the reads that show it well.
#[derive(Clone, Debug)]
struct Allele {
    kind: Kind,
    /// The read's base at the position, then what is inserted or deleted.
    bases: Vec<u8>,
    count: u32,
}

impl Allele {
    /// Whether a read that shows `shown`, whose bases after the first are `bases`, shows it.
    fn is(&self, shown: &Observed, bases: &[u8]) -> bool {
        self.kind == shown.kind && self.bases[0] == shown.base && self.bases[1..] == *bases
    }

    /// Whether enough of `depth` reads show it.
    fn is_good(&self, depth: u32) -> bool {
        let is_long_indel = self.kind != Kind::Substitution && self.bases.len() > 2;
        let min_fraction = if is_long_indel { MIN_FRACTION_LONG_INDEL } else { MIN_FRACTION };
        self.count >= MIN_COUNT && f64::from(self.count) / f64::from(depth) >= min_fraction
    }

    /// Its bases in place of `reference`, which runs on where another allele deletes more.
    fn written_against(&self, reference: &[u8]) -> Vec<u8> {
        match self.kind {
            Kind::Deletion => [&self.bases[..1], &reference[self.bases.len()..]].concat(),
            _ => [&self.bases, &reference[1..]].concat(),
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::reads::tests::{Made, contig, load};

    /// The candidates that `reads` show in `interval`.
    pub(crate) fn candidates(interval: Interval, reads: &PartitionReads<'_>, contig: &[u8]) -> Vec<Candidate> {
        let mut counts = AlleleCounts::default();
        counts.count(interval, reads, contig);
        counts.candidates(reads, contig)
    }

    /// A base other than `base`.
    pub(crate) fn other(base: u8) -> u8 {
        if base == b'A' { b'G' } else { b'A' }
    }

    #[test]
    fn a_candidate_has_an_allele_that_two_reads_show_well() {
        let contig = contig(300);
        let interval = Interval { start: 0, end: 300 };
        let alternate = other(contig[150]);
        let read = |i: usize| Made::along(&contig, &i.to_string(), 50, "200M");
        let mut made: Vec<Made> = (0..10).map(read).collect();
        made[2] = read(2).with(100, alternate, 40);
        made[5] = read(5).with(100, alternate, 9);
        // Another base in one read alone, and the same base as the reference of low quality.
        made[7] = read(7).with(120, other(contig[170]), 40).with(100, contig[150], 3);
        assert!(candidates(interval, &load(&[interval], &made).of_partition(0), &contig).is_empty());

        made[4] = read(4).with(100, alternate, 30);
        let found = candidates(interval, &load(&[interval], &made).of_partition(0), &contig);
        let [candidate] = &found[..] else { panic!("{} candidates", found.len()) };
        assert_eq!((candidate.start, candidate.end()), (150, 151));
        assert_eq!((&candidate.reference[..], &candidate.alternates[..]), (&contig[150..151], &[vec![alternate]][..]));
        assert_eq!((candidate.depth, &candidate.allele_depths[..]), (8, &[6, 2][..]));
        assert!(candidate.is_substitution(AlleleSet::all(1).next().expect("one allele")));
        // Every read, those of low quality too.
        let shown = |allele: Supports, low_quality: bool| {
            let is_shown = |s: &&Support| (s.allele, s.low_quality) == (allele, low_quality);
            let mut reads: Vec<u32> = candidate.support.iter().filter(is_shown).map(|s| s.read).collect();
            reads.sort_unstable();
            reads
        };
        assert_eq!(shown(Supports::Reference, false), [0, 1, 3, 6, 8, 9]);
        assert_eq!(shown(Supports::Reference, true), [7]);
        assert_eq!(shown(Supports::Alternate(0), false), [2, 4]);
        assert_eq!(shown(Supports::Alternate(0), true), [5]);
        assert_eq!((usize::from(candidate.context_before), candidate.context.len()), (CONTEXT, 2 * CONTEXT + 1));
        // One of ten reads shows something else 20 bases on.
        assert_eq!(candidate.context[CONTEXT + 20], 10);
    }

    #[test]
    fn alleles_of_different_lengths_are_written_against_one_reference() {
        let contig = contig(300);
        let interval = Interval { start: 100, end: 200 };
        let cigars = ["200M", "101M2D97M", "101M1I99M"];
        let made: Vec<Made> =
            (0..9).map(|i| Made::along(&contig, &i.to_string(), 50, cigars[i as usize % 3])).collect();
        let found = candidates(interval, &load(&[interval], &made).of_partition(0), &contig);
        let [candidate] = &found[..] else { panic!("{} candidates", found.len()) };
        assert_eq!((candidate.start, &candidate.reference[..]), (150, &contig[150..153]));
        let [base, rest @ ..] = &contig[150..153] else { unreachable!("three bases") };
        let inserted = [&[*base, b'T'], rest].concat();
        assert_eq!(candidate.alternates, [vec![*base], inserted]);
        assert_eq!((candidate.depth, &candidate.allele_depths[..]), (9, &[3, 3, 3][..]));
        assert!(!candidate.is_substitution(AlleleSet::all(2).next().expect("two alleles")));
    }

    #[test]
    fn sets_are_each_allele_and_each_pair() {
        let all: Vec<Vec<u8>> = AlleleSet::all(3).map(|set| set.alleles().collect()).collect();
        assert_eq!(all, [vec![0], vec![1], vec![2], vec![0, 1], vec![0, 2], vec![1, 2]]);
        let pair = AlleleSet::all(3).nth(4).expect("six sets");
        assert_eq!([0, 1, 2].map(|allele| pair.contains(allele)), [true, false, true]);
    }
}

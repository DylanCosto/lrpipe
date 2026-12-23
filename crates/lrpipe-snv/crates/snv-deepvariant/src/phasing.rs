//! Which of the two haplotypes each read and allele of a partition belongs to: DeepVariant's
//! `DirectPhasing`.
//!
//! The partition's substitutions, in order, are the steps of a path. At each, every pair of
//! alleles (one for each haplotype) is scored by the reads that lead to it from the pairs of the
//! step before, and the best pairs are then followed back from the last step. Where no pair is
//! better than the others the path starts anew, and what is on either side is not phased together.

use std::ops::Range;

use crate::alleles::{Candidate, Supports};
use crate::reads::PartitionReads;

/// Partitions with more candidates than this are not phased.
const MAX_CANDIDATES: usize = 5_000;

/// Reads that must show the reference for it to be one of a candidate's alleles.
const MIN_REFERENCE_READS: usize = 3;

/// Reads that must lead to a pair of alleles, on one haplotype or the other, for it to count.
const MIN_LEADING_READS: u32 = 2;

/// An allele of a candidate that is not on the path belongs to a haplotype if this many more of
/// its reads do than belong to the other, of which there may be [`MAX_OTHER_READS`].
const MIN_MORE_READS: u32 = 4;
const MAX_OTHER_READS: u32 = 2;

/// How a candidate's alleles lie on the haplotypes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AllelePhases {
    /// The haplotype (1 or 2) of the reference and of each alternate allele, or 0.
    pub phases: Vec<u8>,
    /// Whether the candidates after it are phased with it while those before it are not.
    pub starts_block: bool,
}

/// A partition's haplotypes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Phasing {
    /// Each read's haplotype (1 or 2), or 0.
    pub reads: Vec<u8>,
    /// How each candidate's alleles lie on them.
    pub candidates: Vec<AllelePhases>,
}

/// An allele at a step.
#[derive(Clone, Copy, Debug)]
struct Vertex {
    /// Its base, or `R` for the reference, which DeepVariant calls `REF`. The order of these
    /// decides between pairs that are supported alike.
    name: u8,
    /// Its number among the candidate's alleles, the reference being 0.
    allele: u8,
    phase: u8,
    starts_block: bool,
}

/// The alleles two haplotypes have at a step.
type Pair = (usize, usize);

/// A candidate on the path.
#[derive(Clone, Copy, Debug)]
struct Step {
    /// Its place among the candidates.
    candidate: usize,
    /// Its first vertex, and how many it has.
    first: usize,
    len: usize,
    /// Where the scores of its pairs are.
    scores: usize,
}

impl Step {
    fn vertices(self) -> Range<usize> {
        self.first..self.first + self.len
    }

    /// The number of a pair of its vertices.
    fn pair(self, (one, two): Pair) -> usize {
        (one - self.first) * self.len + two - self.first
    }
}

/// How well a pair of alleles is supported.
#[derive(Clone, Copy, Debug)]
struct Score {
    score: u32,
    /// The best pair of the step before it, or nothing where the path starts.
    from: Option<Pair>,
}

/// The path, with its sets of reads as bits.
#[derive(Debug)]
struct Path {
    /// The words of a set.
    words: usize,
    steps: Vec<Step>,
    vertices: Vec<Vertex>,
    /// The reads that show each vertex well.
    support: Vec<u64>,
    /// Those of them that show none before it.
    first: Vec<u64>,
    scores: Vec<Option<Score>>,
}

/// Phases `candidates`, unless they are too many.
#[must_use]
pub fn phase(candidates: &[Candidate], reads: &PartitionReads<'_>) -> Option<Phasing> {
    if candidates.len() > MAX_CANDIDATES {
        return None;
    }
    let mut path = Path::new(candidates, reads.len());
    path.score();
    path.trace_back();
    let by_name = path.read_phases(reads.len());
    let mut steps = path.steps.iter().peekable();
    let candidates = candidates
        .iter()
        .enumerate()
        .map(|(i, candidate)| {
            steps
                .next_if(|step| step.candidate == i)
                .and_then(|&step| path.phases(step, candidate.alternates.len() + 1))
                .unwrap_or_else(|| AllelePhases { phases: phases_of_reads(candidate, &by_name), starts_block: false })
        })
        .collect();
    let reads = (0..reads.len()).map(|i| by_name[reads.last_named(i)]).collect();
    Some(Phasing { reads, candidates })
}

/// The haplotype that the reads of each of a candidate's alleles belong to.
fn phases_of_reads(candidate: &Candidate, reads: &[u8]) -> Vec<u8> {
    let mut counts = vec![[0_u32; 3]; candidate.alternates.len() + 1];
    for support in &candidate.support {
        let allele = match support.allele {
            Supports::Reference => 0,
            Supports::Alternate(i) => usize::from(i) + 1,
            Supports::Other => continue,
        };
        counts[allele][usize::from(reads[support.read as usize])] += 1;
    }
    let is_most = |a, b| a >= b + MIN_MORE_READS && b <= MAX_OTHER_READS;
    counts.iter().map(|&[_, one, two]| u8::from(is_most(one, two)) + 2 * u8::from(is_most(two, one))).collect()
}

/// The size of a set of reads.
fn size(set: impl Iterator<Item = u64>) -> u32 {
    set.map(u64::count_ones).sum()
}

impl Path {
    /// Makes a step of each candidate that is a substitution, has two alleles or more, and is not
    /// where one before it that is no substitution reaches to.
    fn new(candidates: &[Candidate], reads: usize) -> Self {
        let words = reads.div_ceil(64);
        let (support, first) = (Vec::new(), Vec::new());
        let mut path = Self { words, steps: Vec::new(), vertices: Vec::new(), support, first, scores: Vec::new() };
        let mut met = vec![0; words];
        let mut indel_end = 0;
        for (i, candidate) in candidates.iter().enumerate() {
            let shows_reference = candidate.support.iter().filter(|s| s.allele == Supports::Reference).count();
            let has_reference = shows_reference >= MIN_REFERENCE_READS;
            if candidate.alternates.len() <= 1 && !has_reference {
                continue;
            }
            let end = candidate.end();
            if end <= indel_end || candidate.alternates.iter().any(|a| a.len() != candidate.reference.len()) {
                indel_end = indel_end.max(end);
                continue;
            }
            let first = path.vertices.len();
            if has_reference {
                path.vertices.push(Vertex { name: b'R', allele: 0, phase: 0, starts_block: false });
            }
            path.vertices.extend(candidate.alternates.iter().zip(1..).map(|(bases, allele)| Vertex {
                name: bases[0],
                allele,
                phase: 0,
                starts_block: false,
            }));
            path.support.resize(path.vertices.len() * words, 0);
            for shown in candidate.support.iter().filter(|s| !s.low_quality) {
                let vertex = match shown.allele {
                    Supports::Reference if has_reference => first,
                    Supports::Alternate(i) => first + usize::from(has_reference) + usize::from(i),
                    _ => continue,
                };
                path.support[vertex * words + shown.read as usize / 64] |= 1 << (shown.read % 64);
            }
            for vertex in first..path.vertices.len() {
                for (word, met) in met.iter_mut().enumerate() {
                    let set = path.support[vertex * words + word];
                    path.first.push(set & !*met);
                    *met |= set;
                }
            }
            let len = path.vertices.len() - first;
            path.steps.push(Step { candidate: i, first, len, scores: path.scores.len() });
            path.scores.resize(path.scores.len() + len * len, None);
        }
        path
    }

    fn support(&self, vertex: usize) -> &[u64] {
        &self.support[vertex * self.words..(vertex + 1) * self.words]
    }

    fn first(&self, vertex: usize) -> &[u64] {
        &self.first[vertex * self.words..(vertex + 1) * self.words]
    }

    /// Whether the names of the first of two pairs come after the second's.
    fn is_named_later(&self, a: Pair, b: Pair) -> bool {
        let names = |(one, two): Pair| (self.vertices[one].name, self.vertices[two].name);
        names(a) > names(b)
    }

    /// Scores every step's pairs.
    fn score(&mut self) {
        // The reads behind each pair of the step before and of this one: for each, those of the
        // first haplotype and then those of the second.
        let (mut before, mut here) = (Vec::new(), Vec::new());
        for (i, step) in self.steps.clone().into_iter().enumerate() {
            here.clear();
            here.resize(2 * step.len * step.len * self.words, 0);
            let led = i.checked_sub(1).and_then(|from| self.lead(self.steps[from], step, &before, &mut here));
            let is_last = i + 1 == self.steps.len();
            if led.is_none_or(|is_phased| !is_phased && !is_last) {
                self.start(step, &mut here);
            }
            std::mem::swap(&mut before, &mut here);
        }
    }

    /// Starts the path at `step`, where each pair is supported by the reads that show it.
    fn start(&mut self, step: Step, here: &mut [u64]) {
        for one in step.vertices() {
            for two in step.vertices() {
                let (a, b) = (self.support(one), self.support(two));
                let pair = step.pair((one, two));
                let count = |set: &[u64]| size(set.iter().copied());
                let score = count(a) + if a == b { 0 } else { count(b) };
                let (set_one, set_two) = here[2 * pair * self.words..][..2 * self.words].split_at_mut(self.words);
                set_one.copy_from_slice(a);
                set_two.copy_from_slice(b);
                self.scores[step.scores + pair] = (one <= two).then_some(Score { score, from: None });
            }
        }
    }

    /// Continues the path from one step to the next, if a read leads there. Tells whether a pair
    /// gained reads by it and some are better than others.
    fn lead(&mut self, from: Step, to: Step, before: &[u64], here: &mut [u64]) -> Option<bool> {
        let words = self.words;
        let mut edges: Vec<(usize, usize)> = Vec::with_capacity(from.len * to.len);
        for v in to.vertices() {
            let shares_a_read = |&u: &usize| self.support(u).iter().zip(self.support(v)).any(|(a, b)| a & b != 0);
            edges.extend(from.vertices().filter(shares_a_read).map(|u| (u, v)));
        }
        if edges.is_empty() {
            return None;
        }
        // An allele no read leads to may follow any.
        for v in to.vertices() {
            if edges.iter().all(|edge| edge.1 != v) {
                edges.extend(from.vertices().map(|u| (u, v)));
            }
        }
        edges.sort_unstable_by_key(|&(u, v)| (self.vertices[u].name, self.vertices[v].name));

        let mut has_gained = false;
        for &(from_one, to_one) in &edges {
            for &(from_two, to_two) in &edges {
                let source = from.pair((from_one, from_two));
                let Some(previous) = self.scores[from.scores + source] else { continue };
                let (one, two) = before[2 * source * words..][..2 * words].split_at(words);
                let one = || self.support(to_one).iter().zip(one).map(|(a, b)| a & b);
                let two = || self.support(to_two).iter().zip(two).map(|(a, b)| a & b);
                let mut score = previous.score;
                if size(one()) >= MIN_LEADING_READS || size(two()) >= MIN_LEADING_READS {
                    let first = self.first(to_one).iter().zip(self.first(to_two)).map(|(a, b)| a | b);
                    score += size(one().zip(two()).map(|(a, b)| a | b)) + size(first) / 2;
                }
                has_gained |= score > previous.score;
                let target = to.pair((to_one, to_two));
                let pair = (from_one, from_two);
                let is_better = self.scores[to.scores + target].is_none_or(|old| {
                    score > old.score
                        || (score == old.score && old.from.is_none_or(|old| self.is_named_later(pair, old)))
                });
                if is_better {
                    let (set_one, set_two) = here[2 * target * words..][..2 * words].split_at_mut(words);
                    for ((set, leading), first) in set_one.iter_mut().zip(one()).zip(self.first(to_one)) {
                        *set = leading | first;
                    }
                    for ((set, leading), first) in set_two.iter_mut().zip(two()).zip(self.first(to_two)) {
                        *set = leading | first;
                    }
                    self.scores[to.scores + target] = Some(Score { score, from: Some(pair) });
                }
            }
        }
        let scores = self.scores[to.scores..][..to.len * to.len].iter().flatten().map(|s| s.score);
        let (least, most) = scores.fold((u32::MAX, 0), |(least, most), s| (least.min(s), most.max(s)));
        Some(has_gained && most > least.saturating_add(1))
    }

    /// The best pair of a step, unless all are as good.
    fn best(&self, step: Step) -> Option<Pair> {
        let mut best: Option<(Pair, u32)> = None;
        let mut differ = false;
        for pair in step.vertices().flat_map(|one| step.vertices().map(move |two| (one, two))) {
            let Some(Score { score, .. }) = self.scores[step.scores + step.pair(pair)] else { continue };
            differ |= best.is_some_and(|(_, most)| score != most);
            if best.is_none_or(|(old, most)| score > most || (score == most && self.is_named_later(pair, old))) {
                best = Some((pair, score));
            }
        }
        best.filter(|_| differ).map(|(pair, _)| pair)
    }

    /// Follows the best pairs back from the last step, giving each haplotype its alleles.
    fn trace_back(&mut self) {
        let mut at = self.steps.len();
        // The first pair of the block after the one that is followed.
        let mut start: Option<Pair> = None;
        while let Some((last, best)) = (0..at).rev().find_map(|i| Some((i, self.best(self.steps[i])?))) {
            self.mark_start(start);
            let (mut pair, mut later) = (best, None);
            at = last;
            loop {
                let step = self.steps[at];
                let place = step.scores + step.pair(pair);
                let Score { score, from } = self.scores[place].expect("a pair on the path has a score");
                // Whether the step after gained no reads by coming from here, which ends the block.
                let is_apart = later == Some(score);
                let is_alone = later.is_none() && from.is_none();
                let is_phased = pair.0 != pair.1 && !is_apart && !is_alone;
                self.vertices[pair.0].phase = u8::from(is_phased);
                self.vertices[pair.1].phase = 2 * u8::from(is_phased);
                if !is_apart || at == 0 {
                    start = Some(pair);
                }
                match from {
                    Some(from) if !is_apart => (pair, later, at) = (from, Some(score), at - 1),
                    _ => break,
                }
            }
        }
        self.mark_start(start);
    }

    fn mark_start(&mut self, pair: Option<Pair>) {
        if let Some((one, two)) = pair {
            self.vertices[one].starts_block = true;
            self.vertices[two].starts_block = true;
        }
    }

    /// The haplotype each read shows more alleles of.
    fn read_phases(&self, reads: usize) -> Vec<u8> {
        let mut counts = vec![[0_u32; 3]; reads];
        for (i, vertex) in self.vertices.iter().enumerate().filter(|(_, vertex)| vertex.phase != 0) {
            for (word, &set) in self.support(i).iter().enumerate() {
                let mut set = set;
                while set != 0 {
                    counts[word * 64 + set.trailing_zeros() as usize][usize::from(vertex.phase)] += 1;
                    set &= set - 1;
                }
            }
        }
        counts.iter().map(|&[_, one, two]| u8::from(one > two) + 2 * u8::from(two > one)).collect()
    }

    /// The haplotypes of the `alleles` alleles of a step's candidate, if the path has one on each.
    fn phases(&self, step: Step, alleles: usize) -> Option<AllelePhases> {
        let vertices = &self.vertices[step.vertices()];
        let mut phases = vec![0; alleles];
        for phase in [1, 2] {
            phases[usize::from(vertices.iter().find(|v| v.phase == phase)?.allele)] = phase;
        }
        // DeepVariant looks at the last allele alone.
        Some(AllelePhases { phases, starts_block: vertices.last()?.starts_block })
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::alleles::tests::{candidates, other};
    use crate::reads::Reads;
    use crate::reads::tests::{Made, contig, load};
    use crate::regions::Interval;

    pub(crate) const INTERVAL: Interval = Interval { start: 0, end: 500 };

    /// Six reads from 100 to 400 of a contig, of which the first, third and fifth have other bases
    /// at `sites`. The fourth is on the reverse strand.
    pub(crate) fn two_haplotypes(contig: &[u8], sites: &[usize]) -> Reads {
        let read = |i: usize| {
            let mut made = Made::along(contig, &format!("r{i}"), 100, "300M");
            made.flags = if i == 3 { 0x10 } else { 0 };
            if i.is_multiple_of(2) {
                made = sites.iter().fold(made, |made, &site| made.with(site - 100, other(contig[site]), 40));
            }
            made
        };
        load(&[INTERVAL], &(0..6).map(read).collect::<Vec<_>>())
    }

    #[test]
    fn reads_that_show_the_same_alleles_are_of_one_haplotype() {
        let contig = contig(500);
        let reads = two_haplotypes(&contig, &[200, 250]);
        let reads = reads.of_partition(0);
        let candidates = candidates(INTERVAL, &reads, &contig);
        assert_eq!(candidates.iter().map(|c| c.start).collect::<Vec<_>>(), [200, 250]);
        let Phasing { reads, candidates } = phase(&candidates, &reads).expect("few candidates");
        assert_eq!(reads, [2, 1, 2, 1, 2, 1]);
        let expected = [true, false].map(|starts_block| AllelePhases { phases: vec![1, 2], starts_block });
        assert_eq!(candidates, expected);
    }

    #[test]
    fn one_candidate_alone_is_not_phased() {
        let contig = contig(500);
        let reads = two_haplotypes(&contig, &[200]);
        let reads = reads.of_partition(0);
        let Phasing { reads, candidates } =
            phase(&candidates(INTERVAL, &reads, &contig), &reads).expect("few candidates");
        assert_eq!(reads, [0; 6]);
        assert_eq!(candidates, [AllelePhases { phases: vec![0, 0], starts_block: false }]);
    }
}

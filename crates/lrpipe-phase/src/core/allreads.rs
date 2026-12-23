//! Phasing from every read (`lrpipe phase --accuracy`).
//!
//! WhatsHap's dynamic program is exact, but its work doubles with each read over a variant, so it
//! sees at most 15 of them there. This solver takes all reads and keeps the best partial solutions
//! instead ([`search`]), under a likelihood rather than a count of corrections:
//!
//! * a read comes from either copy with the same probability, and shows the wrong allele of a
//!   variant with the probability its weight gives (`quality`, Phred-scaled odds);
//! * a read is misplaced with the probability its mapping quality gives, and then says nothing;
//! * a variant has an error rate of its own, estimated from how well its reads agree with their
//!   other variants ([`site_errors`]): a false heterozygous call, or an indel in a repeat that
//!   the reads cannot tell apart, loses its say over its neighbours.
//!
//! Each block is solved on one thread with sums in a fixed order, so the result does not depend
//! on the number of threads.

use rayon::prelude::*;

use super::read::{ALT_ALLELE, REF_ALLELE, ReadSet};

/// How [`solve`] searches and what it trusts. The reasons given for the numbers are measurements
/// on chromosomes 20 to 22 of a genome with known phasing, HiFi at about 60x, with the alleles
/// `--accuracy` reads.
#[derive(Clone, Debug)]
pub struct Settings {
    /// Partial solutions kept at a variant.
    pub beam: usize,
    /// Partial solutions whose log-likelihood is this much below the best are dropped.
    pub margin: f64,
    /// Rounds of solving, with the variants' error rates estimated between them (1: every variant
    /// is trusted as its reads' weights say).
    pub rounds: usize,
    /// A variant's error rate before its reads are seen, and the number of reads this counts as.
    pub site_error: f64,
    pub site_error_reads: f64,
    /// The least probability that a read is misplaced or chimeric, whatever its mapping quality.
    pub misplaced: f64,
    /// A block ends where the solution is less than this much likelier (natural logarithm) than
    /// the one with the copies exchanged from there on.
    pub min_link: f64,
    /// A variant is left unphased if its phase is less than this much likelier than the other.
    pub min_variant: f64,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            // From 8 and 20 to 512 and 100 the errors are the same.
            beam: 32,
            margin: 20.0,
            // One round trusts false calls: 24 switch errors where two make 11 (Hamming distance
            // 1,244 against 122). A third changes the errors by one.
            rounds: 2,
            // From 0.001 to 0.05 the errors are the same within one. Two reads are as much as one
            // read of each copy says; half a read gives the same errors, eight reads five
            // more, since they outvote the few reads of a weak link.
            site_error: 0.01,
            site_error_reads: 2.0,
            // From 1e-6 to 1e-2 the errors are the same.
            misplaced: 1e-3,
            // A link that is wrong with a probability above 1/4 is not made: a wrong one counts
            // as much as three right ones, since it puts all variants beyond it on the wrong
            // copy where a block's end only leaves the question open. (No threshold: 22 switch
            // errors, Hamming distance 697, N50 490 kb; this one: 11, 122, 458 kb; nine to one: 8,
            // 43, 424 kb.)
            min_link: 3f64.ln(),
            // Leaving out one variant costs little more than that variant, so that it needs nine
            // to one.
            min_variant: 9f64.ln(),
        }
    }
}

/// The phase of one variant.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Phase {
    /// The allele on the first copy; the second copy has the other one.
    pub first_allele: i32,
    /// Index of the block's leftmost variant.
    pub block: usize,
    /// How much likelier this phase is than the other one, all else kept (natural logarithm).
    pub support: f64,
}

/// One variant of a read.
#[derive(Clone, Copy, Debug)]
struct Observation {
    /// Index into the block's variants.
    variant: usize,
    /// The read has the reference allele.
    reference: bool,
    /// Probability that the allele is wrong, by the read alone.
    error: f64,
}

#[derive(Clone, Debug)]
struct Fragment {
    observations: Vec<Observation>,
    /// Probability that the read is not from here.
    misplaced: f64,
}

/// An observation's log-odds for its allele (positive: reference) and its normaliser.
///
/// With wrong-allele probability `e`, a read's likelihood on the first copy is
/// `prod(1 - e or e)`; relative to a read that says nothing (`1/2` per variant) and averaged over
/// both copies that is `exp(sum(norm)) * cosh(sum(odds * phase) / 2)`.
#[derive(Clone, Copy, Debug)]
struct Evidence {
    odds: f64,
    norm: f64,
}

impl Observation {
    fn evidence(&self, site_error: f64) -> Evidence {
        let e = (self.error + site_error - 2.0 * self.error * site_error).clamp(1e-9, 0.5);
        let odds = ((1.0 - e) / e).ln();
        Evidence {
            odds: if self.reference { odds } else { -odds },
            norm: 0.5 * (e * (1.0 - e)).ln() + std::f64::consts::LN_2,
        }
    }
}

/// Log-likelihood of a read relative to one that says nothing: the average over the two copies,
/// `exp(norm) * cosh(odds / 2)`, unless the read is misplaced.
fn read_likelihood(odds: f64, norm: f64, misplaced: f64) -> f64 {
    let odds = odds.abs();
    let ln_cosh = 0.5 * odds + (-odds).exp().ln_1p() - std::f64::consts::LN_2;
    let placed = norm + ln_cosh;
    // A read of a thousand variants is likelier than one that says nothing by more than `exp` holds.
    if placed > 0.0 {
        placed + (misplaced * (-placed).exp() + (1.0 - misplaced)).ln()
    } else {
        (misplaced + (1.0 - misplaced) * placed.exp()).ln()
    }
}

/// One block's variants and reads.
struct Block {
    /// Indices of the block's variants, ascending.
    variants: Vec<usize>,
    /// Ordered by first variant.
    fragments: Vec<Fragment>,
    /// For each variant, the reads over it: (fragment, observation in the fragment).
    over: Vec<Vec<(usize, usize)>>,
}

impl Block {
    fn new(variants: Vec<usize>, fragments: Vec<Fragment>) -> Self {
        let mut over = vec![Vec::new(); variants.len()];
        for (f, fragment) in fragments.iter().enumerate() {
            for (o, observation) in fragment.observations.iter().enumerate() {
                over[observation.variant].push((f, o));
            }
        }
        Block { variants, fragments, over }
    }

    fn evidence(&self, site_errors: &[f64]) -> Vec<Vec<Evidence>> {
        self.fragments
            .iter()
            .map(|f| f.observations.iter().map(|o| o.evidence(site_errors[o.variant])).collect())
            .collect()
    }
}

/// `true`: the first copy has the variant's reference allele.
type Phases = Vec<bool>;

fn signed(odds: f64, phase: bool) -> f64 {
    if phase { odds } else { -odds }
}

/// Phases of the variants up to one, with what the reads that go on say about them.
#[derive(Clone, Debug)]
struct Partial {
    likelihood: f64,
    /// Index into the search's history.
    node: usize,
    /// Per slot, the read's log-odds for the first copy and its likelihood.
    reads: Vec<(f64, f64)>,
}

impl Partial {
    /// Whether every further variant changes both likelihoods by the same: the reads that go on
    /// put the variants before on the same copies, or all of them on the other one.
    fn continues_as(&self, other: &Partial) -> bool {
        let pairs = || self.reads.iter().zip(&other.reads);
        pairs().all(|(a, b)| a.0 == b.0) || pairs().all(|(a, b)| a.0 == -b.0)
    }
}

/// The likeliest phases, by a search from left to right that keeps the best partial solutions.
fn search(block: &Block, evidence: &[Vec<Evidence>], settings: &Settings) -> Phases {
    const FREE: usize = usize::MAX;
    // The reads that go on over the current variant each hold a slot.
    let mut slots: Vec<usize> = Vec::new();
    let mut slot_of = vec![FREE; block.fragments.len()];
    let mut norms = vec![0.0; block.fragments.len()];
    let mut partials = vec![Partial { likelihood: 0.0, node: FREE, reads: Vec::new() }];
    // (node before, phase)
    let mut history: Vec<(usize, bool)> = Vec::new();
    for (v, over) in block.over.iter().enumerate() {
        for &(f, _) in over.iter().filter(|&&(_, o)| o == 0) {
            let slot = slots.iter().position(|&s| s == FREE).unwrap_or(slots.len());
            if slot == slots.len() {
                slots.push(FREE);
                partials.iter_mut().for_each(|p| p.reads.push((0.0, 0.0)));
            }
            slots[slot] = f;
            slot_of[f] = slot;
        }
        for &(f, o) in over {
            norms[f] += evidence[f][o].norm;
        }
        // The first variant's phase only names the copies.
        let choices: &[bool] = if v == 0 { &[true] } else { &[true, false] };
        // (likelihood, partial solution, phase)
        let mut candidates: Vec<(f64, usize, bool)> = Vec::with_capacity(choices.len() * partials.len());
        for (i, partial) in partials.iter().enumerate() {
            for &phase in choices {
                let change: f64 = over
                    .iter()
                    .map(|&(f, o)| {
                        let (odds, before) = partial.reads[slot_of[f]];
                        let odds = odds + signed(evidence[f][o].odds, phase);
                        read_likelihood(odds, norms[f], block.fragments[f].misplaced) - before
                    })
                    .sum();
                candidates.push((partial.likelihood + change, i, phase));
            }
        }
        // (stable: equal solutions stay in order)
        candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
        let least = candidates[0].0 - settings.margin;
        candidates.truncate(settings.beam);
        candidates.retain(|c| c.0 >= least);
        let mut next: Vec<Partial> = Vec::with_capacity(candidates.len());
        for (likelihood, i, phase) in candidates {
            let mut reads = partials[i].reads.clone();
            for &(f, o) in over {
                let read = &mut reads[slot_of[f]];
                if o + 1 == evidence[f].len() {
                    *read = (0.0, 0.0);
                } else {
                    read.0 += signed(evidence[f][o].odds, phase);
                    read.1 = read_likelihood(read.0, norms[f], block.fragments[f].misplaced);
                }
            }
            let partial = Partial { likelihood, node: history.len(), reads };
            if !next.iter().any(|better| better.continues_as(&partial)) {
                history.push((partials[i].node, phase));
                next.push(partial);
            }
        }
        for &(f, _) in over.iter().filter(|&&(f, o)| o + 1 == evidence[f].len()) {
            slots[slot_of[f]] = FREE;
        }
        partials = next;
    }
    let mut phases = vec![true; block.variants.len()];
    let mut node = partials[0].node;
    for phase in phases.iter_mut().rev() {
        let (before, p) = history[node];
        *phase = p;
        node = before;
    }
    phases
}

/// How much the log-likelihood falls when one variant's phase, or the copies from one link on,
/// are exchanged (negative: it rises).
struct Support {
    variants: Vec<f64>,
    /// `links[i]`: between variants `i` and `i + 1`
    links: Vec<f64>,
}

fn support(block: &Block, evidence: &[Vec<Evidence>], phases: &Phases) -> Support {
    let n = block.variants.len();
    let mut variants = vec![0.0; n];
    // differences between neighbouring links, as a read's changes hold from one of its variants to the next
    let mut steps = vec![0.0; n + 1];
    for (fragment, evidence) in block.fragments.iter().zip(evidence) {
        let total: f64 =
            fragment.observations.iter().zip(evidence).map(|(o, e)| signed(e.odds, phases[o.variant])).sum();
        let norm: f64 = evidence.iter().map(|e| e.norm).sum();
        let now = read_likelihood(total, norm, fragment.misplaced);
        let mut left = 0.0;
        for (i, (o, e)) in fragment.observations.iter().zip(evidence).enumerate() {
            let odds = signed(e.odds, phases[o.variant]);
            variants[o.variant] += now - read_likelihood(total - 2.0 * odds, norm, fragment.misplaced);
            left += odds;
            if let Some(next) = fragment.observations.get(i + 1) {
                let change = now - read_likelihood(2.0 * left - total, norm, fragment.misplaced);
                steps[o.variant] += change;
                steps[next.variant] -= change;
            }
        }
    }
    let mut links = Vec::with_capacity(n);
    let mut sum = 0.0;
    for step in &steps[..n.saturating_sub(1)] {
        sum += step;
        links.push(sum);
    }
    Support { variants, links }
}

/// Exchanges single phases and links while that makes the reads likelier. (The search can miss
/// such a change only if its solutions did not fit into the beam.)
fn improve(block: &Block, evidence: &[Vec<Evidence>], phases: &mut Phases) -> Support {
    // Below this, a change is rounding.
    const LEAST: f64 = -1e-6;
    let mut now = support(block, evidence, phases);
    for _ in 0..block.variants.len() {
        let worst = |s: &[f64]| s.iter().copied().enumerate().min_by(|a, b| a.1.total_cmp(&b.1));
        let (variant, link) = (worst(&now.variants), worst(&now.links));
        match (variant, link) {
            (Some((v, a)), l) if a < LEAST && l.is_none_or(|(_, b)| a <= b) => phases[v] = !phases[v],
            (_, Some((l, b))) if b < LEAST => phases[l + 1..].iter_mut().for_each(|p| *p = !*p),
            _ => break,
        }
        now = support(block, evidence, phases);
    }
    now
}

/// Each variant's error rate: how often its reads show the allele of the other copy than the one
/// their other variants put them on.
fn site_errors(block: &Block, evidence: &[Vec<Evidence>], phases: &Phases, settings: &Settings) -> Vec<f64> {
    let mut wrong = vec![settings.site_error * settings.site_error_reads; block.variants.len()];
    let mut reads = vec![settings.site_error_reads; block.variants.len()];
    for (fragment, evidence) in block.fragments.iter().zip(evidence) {
        let total: f64 =
            fragment.observations.iter().zip(evidence).map(|(o, e)| signed(e.odds, phases[o.variant])).sum();
        for (o, e) in fragment.observations.iter().zip(evidence) {
            let others = total - signed(e.odds, phases[o.variant]);
            let first_copy = 1.0 / (1.0 + (-others).exp());
            let agrees = if o.reference == phases[o.variant] { first_copy } else { 1.0 - first_copy };
            // A read whose other variants do not place it counts for as much as they do.
            let known = (2.0 * first_copy - 1.0).abs();
            wrong[o.variant] += known * (1.0 - agrees);
            reads[o.variant] += known;
        }
    }
    wrong.iter().zip(&reads).map(|(w, r)| (w / r).min(0.5)).collect()
}

/// The phases of a block's variants; the block is ended and variants are left out where the reads
/// do not decide.
fn solve_block(block: &Block, settings: &Settings) -> Vec<(usize, Phase)> {
    let mut evidence = block.evidence(&vec![0.0; block.variants.len()]);
    let mut phases = search(block, &evidence, settings);
    for _ in 1..settings.rounds {
        let errors = site_errors(block, &evidence, &phases, settings);
        evidence = block.evidence(&errors);
        phases = search(block, &evidence, settings);
    }
    let support = improve(block, &evidence, &mut phases);
    let mut phased: Vec<(usize, Phase)> = Vec::with_capacity(block.variants.len());
    // Where the current piece of the block starts in `phased`.
    let mut start = 0;
    for (v, &variant) in block.variants.iter().enumerate() {
        if support.variants[v] > settings.min_variant {
            let phase = Phase {
                first_allele: if phases[v] { REF_ALLELE } else { ALT_ALLELE },
                block: phased.get(start).map_or(variant, |&(leftmost, _)| leftmost),
                support: support.variants[v],
            };
            phased.push((variant, phase));
        }
        if support.links.get(v).is_none_or(|&link| link <= settings.min_link) {
            // A variant on its own has no phase.
            if phased.len() == start + 1 {
                phased.pop();
            }
            start = phased.len();
        }
    }
    phased
}

/// The blocks that the reads connect.
fn blocks(n_variants: usize, reads: Vec<Vec<Observation>>, misplaced: &[f64]) -> Vec<Block> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    // The representative of a block is its leftmost variant.
    let mut parent: Vec<usize> = (0..n_variants).collect();
    for read in &reads {
        for pair in read.windows(2) {
            let (a, b) = (root(&mut parent, pair[0].variant), root(&mut parent, pair[1].variant));
            parent[a.max(b)] = a.min(b);
        }
    }
    const NONE: usize = usize::MAX;
    let mut block_of = vec![NONE; n_variants];
    let mut index_in = vec![0; n_variants];
    let mut variants: Vec<Vec<usize>> = Vec::new();
    for v in 0..n_variants {
        let r = root(&mut parent, v);
        if r == v {
            block_of[v] = variants.len();
            variants.push(Vec::new());
        }
        block_of[v] = block_of[r];
        index_in[v] = variants[block_of[v]].len();
        variants[block_of[v]].push(v);
    }
    let mut fragments: Vec<Vec<Fragment>> = vec![Vec::new(); variants.len()];
    for (mut observations, &misplaced) in reads.into_iter().zip(misplaced) {
        // A read of one variant says nothing about phases.
        let [first, _, ..] = observations[..] else { continue };
        let block = block_of[first.variant];
        for o in &mut observations {
            o.variant = index_in[o.variant];
        }
        fragments[block].push(Fragment { observations, misplaced });
    }
    variants.into_iter().zip(fragments).filter(|(v, _)| v.len() > 1).map(|(v, f)| Block::new(v, f)).collect()
}

/// The blocks of `reads` over `positions` (ascending).
fn blocks_of(reads: &ReadSet, positions: &[i32], settings: &Settings) -> Vec<Block> {
    let observations = reads
        .iter()
        .map(|read| {
            read.variants
                .iter()
                .filter(|v| v.quality > 0 && (v.allele == REF_ALLELE || v.allele == ALT_ALLELE))
                .filter_map(|v| {
                    let variant = positions.binary_search(&v.position).ok()?;
                    let error = 1.0 / (1.0 + 10f64.powf(f64::from(v.quality) / 10.0));
                    Some(Observation { variant, reference: v.allele == REF_ALLELE, error })
                })
                .collect()
        })
        .collect();
    let misplaced: Vec<f64> = reads
        .iter()
        .map(|read| {
            let quality = read.mapqs.iter().copied().max().unwrap_or(0).max(0);
            10f64.powf(-f64::from(quality) / 10.0).clamp(settings.misplaced, 0.5)
        })
        .collect();
    blocks(positions.len(), observations, &misplaced)
}

/// The phase of each of `positions` (ascending) that the reads give one, in order.
///
/// `reads` must be sorted; every variant must be heterozygous with alleles 0 and 1.
pub fn solve(reads: &ReadSet, positions: &[i32], settings: &Settings) -> Vec<(usize, Phase)> {
    let mut phases: Vec<(usize, Phase)> = blocks_of(reads, positions, settings)
        .par_iter()
        .map(|b| solve_block(b, settings))
        .collect::<Vec<_>>()
        .into_iter()
        .flatten()
        .collect();
    phases.sort_by_key(|&(v, _)| v);
    phases
}

#[cfg(test)]
mod tests {
    use super::super::read::{Read, ReadSet};
    use super::*;

    /// Reads from (position, allele, quality) lists with mapping quality 60, sorted.
    fn read_set(reads: &[&[(i32, i32, i32)]]) -> ReadSet {
        let mut set = ReadSet::new();
        for (i, variants) in reads.iter().enumerate() {
            let mut read = Read::new(&format!("read{i}"), 60, 0, 0);
            for &(position, allele, quality) in *variants {
                read.add_variant(position, allele, quality);
            }
            set.add(read).unwrap();
        }
        set.sort();
        set
    }

    /// (first copy's allele, block) of every position, `None` where unphased.
    fn phased(reads: &ReadSet) -> Vec<Option<(i32, usize)>> {
        phased_with(reads, &Settings::default())
    }

    fn phased_with(reads: &ReadSet, settings: &Settings) -> Vec<Option<(i32, usize)>> {
        let positions = reads.get_positions();
        let mut result = vec![None; positions.len()];
        for (v, p) in solve(reads, &positions, settings) {
            result[v] = Some((p.first_allele, p.block));
        }
        result
    }

    /// A small generator (xorshift), so that the tests need no crate and no seed from outside.
    struct Random(u64);

    impl Random {
        fn below(&mut self, n: u64) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) % n
        }
    }

    #[test]
    fn copies_are_read_off_consistent_reads() {
        let reads = read_set(&[
            &[(10, 0, 30), (20, 1, 30), (30, 1, 30)],
            &[(10, 1, 30), (20, 0, 30), (30, 0, 30)],
            &[(20, 1, 30), (30, 1, 30), (40, 0, 30)],
        ]);
        assert_eq!(phased(&reads), [Some((0, 0)), Some((1, 0)), Some((1, 0)), Some((0, 0))]);
    }

    #[test]
    fn reads_of_thousands_of_variants_have_a_likelihood() {
        let copies = [0, 1].map(|copy| (0..5000).map(|i| (10 * i, copy, 40)).collect::<Vec<_>>());
        let reads = read_set(&copies.iter().map(Vec::as_slice).collect::<Vec<_>>());
        assert_eq!(phased(&reads), vec![Some((0, 0)); 5000]);
    }

    #[test]
    fn weights_decide_not_the_number_of_reads() {
        // Four reads put the first alleles together, eight put them apart.
        let link = |together: i32, apart: i32| {
            let mut lists: Vec<Vec<(i32, i32, i32)>> = Vec::new();
            for i in 0..4 {
                lists.push(vec![(10, i % 2, together), (20, i % 2, together)]);
                lists.push(vec![(10, 0, apart), (20, 1, apart)]);
                lists.push(vec![(10, 1, apart), (20, 0, apart)]);
            }
            read_set(&lists.iter().map(Vec::as_slice).collect::<Vec<_>>())
        };
        // (With one round, the variants keep the weights of their reads.)
        let settings = Settings { rounds: 1, ..Settings::default() };
        assert_eq!(phased_with(&link(30, 5), &settings), [Some((0, 0)), Some((0, 0))]);
        assert_eq!(phased_with(&link(5, 30), &settings), [Some((0, 0)), Some((1, 0))]);
    }

    #[test]
    fn a_false_heterozygous_call_does_not_decide_for_its_neighbours() {
        // The reads at 30 do not tell the copies apart, but by chance 12 of 20 agree with the
        // first copy on the left and 12 of 20 with the second one on the right.
        let mut lists = Vec::new();
        for i in 0..20 {
            let copy = i % 2;
            let (left, right) = if i < 12 { (copy, 1 - copy) } else { (1 - copy, copy) };
            lists.push(vec![(10, copy, 30), (20, 1 - copy, 30), (30, left, 30)]);
            lists.push(vec![(30, right, 30), (40, copy, 30), (50, copy, 30)]);
        }
        // Three reads reach across it.
        for copy in [0, 1, 1] {
            lists.push(vec![(20, 1 - copy, 30), (40, copy, 30)]);
        }
        let lists: Vec<&[(i32, i32, i32)]> = lists.iter().map(Vec::as_slice).collect();
        let reads = read_set(&lists);
        let right = [Some((0, 0)), Some((1, 0)), Some((0, 0)), Some((0, 0))];
        let without_the_call = |rounds| {
            let mut phases = phased_with(&reads, &Settings { rounds, min_link: 0.0, ..Settings::default() });
            phases.remove(2);
            phases
        };
        assert_eq!(without_the_call(Settings::default().rounds), right);
        // Trusting it as much as the others goes wrong.
        assert_ne!(without_the_call(1), right);
    }

    #[test]
    fn blocks_end_where_reads_are_split_evenly() {
        let mut lists: Vec<&[(i32, i32, i32)]> = Vec::new();
        for _ in 0..10 {
            lists.push(&[(10, 0, 30), (20, 0, 30)]);
            lists.push(&[(10, 1, 30), (20, 1, 30)]);
            lists.push(&[(30, 0, 30), (40, 0, 30)]);
            lists.push(&[(30, 1, 30), (40, 1, 30)]);
        }
        lists.push(&[(20, 0, 30), (30, 0, 30)]);
        let one_read = phased(&read_set(&lists));
        assert_eq!(one_read, [Some((0, 0)); 4]);
        lists.push(&[(20, 0, 30), (30, 1, 30)]);
        let split = phased(&read_set(&lists));
        assert_eq!(split, [Some((0, 0)), Some((0, 0)), Some((0, 2)), Some((0, 2))]);
    }

    #[test]
    fn interleaved_blocks_stay_apart() {
        let reads = read_set(&[&[(10, 0, 30), (30, 1, 30)], &[(20, 0, 30), (40, 0, 30)]]);
        assert_eq!(phased(&reads), [Some((0, 0)), Some((0, 1)), Some((1, 0)), Some((0, 1))]);
    }

    /// Random reads of `n` variants over random copies, with one wrong allele in ten.
    fn random_reads(random: &mut Random, n: usize, count: usize) -> ReadSet {
        let truth: Vec<i32> = (0..n).map(|_| random.below(2) as i32).collect();
        let mut lists = Vec::new();
        for _ in 0..count {
            let (start, copy) = (random.below(n as u64 - 1) as usize, random.below(2) as i32);
            let end = (start + 2 + random.below(5) as usize).min(n);
            lists.push(
                (start..end)
                    .map(|v| {
                        let wrong = i32::from(random.below(10) == 0);
                        (10 * v as i32, truth[v] ^ copy ^ wrong, 5 + random.below(30) as i32)
                    })
                    .collect::<Vec<_>>(),
            );
        }
        let lists: Vec<&[(i32, i32, i32)]> = lists.iter().map(Vec::as_slice).collect();
        read_set(&lists)
    }

    /// The log-likelihood of all reads of a block, given the phases.
    fn likelihood(block: &Block, evidence: &[Vec<Evidence>], phases: &[bool]) -> f64 {
        block
            .fragments
            .iter()
            .zip(evidence)
            .map(|(f, e)| {
                let odds = f.observations.iter().zip(e).map(|(o, e)| signed(e.odds, phases[o.variant])).sum();
                read_likelihood(odds, e.iter().map(|e| e.norm).sum(), f.misplaced)
            })
            .sum()
    }

    #[test]
    fn the_search_finds_the_likeliest_phases() {
        let mut random = Random(0x9e37_79b9_7f4a_7c15);
        for _ in 0..200 {
            let reads = random_reads(&mut random, 9, 25);
            let positions = reads.get_positions();
            let settings = Settings::default();
            for block in blocks_of(&reads, &positions, &settings) {
                let n = block.variants.len();
                let evidence = block.evidence(&vec![0.0; n]);
                let found = likelihood(&block, &evidence, &search(&block, &evidence, &settings));
                let best = (0..1u32 << (n - 1))
                    .map(|bits| {
                        let phases: Vec<bool> = (0..n).map(|v| v == 0 || bits >> (v - 1) & 1 == 1).collect();
                        likelihood(&block, &evidence, &phases)
                    })
                    .fold(f64::MIN, f64::max);
                assert!((found - best).abs() < 1e-6, "found {found}, best {best}");
            }
        }
    }

    #[test]
    fn support_is_the_change_in_likelihood() {
        let mut random = Random(42);
        let reads = random_reads(&mut random, 12, 40);
        let settings = Settings::default();
        for block in blocks_of(&reads, &reads.get_positions(), &settings) {
            let n = block.variants.len();
            let evidence = block.evidence(&vec![0.01; n]);
            let phases = search(&block, &evidence, &settings);
            let now = likelihood(&block, &evidence, &phases);
            let support = support(&block, &evidence, &phases);
            for v in 0..n {
                let mut other = phases.clone();
                other[v] = !other[v];
                assert!((now - likelihood(&block, &evidence, &other) - support.variants[v]).abs() < 1e-6);
                if v + 1 < n {
                    let mut other = phases.clone();
                    other[v + 1..].iter_mut().for_each(|p| *p = !*p);
                    assert!((now - likelihood(&block, &evidence, &other) - support.links[v]).abs() < 1e-6);
                }
            }
        }
    }

    #[test]
    fn the_number_of_threads_changes_nothing() {
        let mut random = Random(7);
        let reads = random_reads(&mut random, 400, 900);
        let positions = reads.get_positions();
        let with = |threads| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| solve(&reads, &positions, &Settings::default()))
        };
        assert_eq!(with(1), with(4));
    }
}

//! Alleles of long reads by local haplotypes (`phase --accuracy`).
//!
//! WhatsHap asks of each variant alone whether a read's stretch is closer to the reference or to
//! the variant's allele. Next to another variant of the sample, above all an indel in a repeat,
//! both answers can be wrong: a base after a shortened run of T is compared with the wrong base.
//! Here a read is aligned to the haplotypes of a whole locus: the reference with every called
//! allele of the sample as a detour, also homozygous and multi-ALT ones, over a window that holds
//! the repeats the variants lie in. A variant's allele is that of the cheapest path, and its
//! quality is how much more the cheapest path with the other allele costs, so that a neighbour is
//! explained and does not decide. Costs are phred-scaled error rates of HiFi reads, by base
//! quality and by the length of the repeat a gap lies in.

use crate::vcf::VcfVariant;

/// Bases between a locus's outermost repeat or variant and the edge of its window.
const FLANK: i64 = 12;

/// The longest stretch searched for the end of a repeat, per side.
const MAX_REPEAT: i64 = 400;

/// Cost of a deleted base in a run of that many equal bases (index 0 is unused): the phred-scaled
/// share of HiFi reads with one base less, over 6 Mb of chr20 away from called variants.
const DELETION: [i32; 21] = [29, 29, 26, 22, 19, 17, 14, 13, 11, 11, 10, 9, 9, 9, 8, 7, 7, 7, 6, 6, 6];
/// The same for one base more.
const INSERTION: [i32; 21] = [31, 31, 29, 26, 23, 21, 19, 17, 15, 14, 14, 12, 12, 11, 11, 10, 10, 10, 10, 9, 9];

/// Settings of the detection, see [`Loci`].
#[derive(Clone, Copy, Debug)]
pub struct LocalSettings {
    /// Cost of each further base of a gap
    pub gap_extension: i32,
    /// The same in a repeat of units of two to six bases
    pub repeat_gap_extension: i32,
    /// Largest cost of a mismatching base
    pub max_mismatch: i32,
    /// Smallest quality that is an opinion
    pub min_quality: i32,
    /// Largest quality
    pub max_quality: i32,
    /// Bases next to a read's end that are not used
    pub read_end: i64,
    /// Whether homozygous calls can be passed by
    pub free_homozygous: bool,
}

impl Default for LocalSettings {
    fn default() -> Self {
        LocalSettings {
            gap_extension: 12,
            repeat_gap_extension: 4,
            max_mismatch: 40,
            min_quality: 5,
            max_quality: 40,
            read_end: 0,
            free_homozygous: true,
        }
    }
}

impl LocalSettings {
    pub fn from_env() -> Self {
        let mut s = Self::default();
        let get = |k: &str| std::env::var(k).ok().map(|v| v.parse::<i32>().unwrap());
        if let Some(v) = get("LH_EXT") {
            s.gap_extension = v
        }
        if let Some(v) = get("LH_REXT") {
            s.repeat_gap_extension = v
        }
        if let Some(v) = get("LH_MM") {
            s.max_mismatch = v
        }
        if let Some(v) = get("LH_MINQ") {
            s.min_quality = v
        }
        if let Some(v) = get("LH_MAXQ") {
            s.max_quality = v
        }
        if let Some(v) = get("LH_END") {
            s.read_end = v.into()
        }
        if let Some(v) = get("LH_HOM") {
            s.free_homozygous = v != 0
        }
        s
    }
}

/// A variant called in the sample.
#[derive(Clone, Debug)]
pub struct CalledSite {
    pub variant: VcfVariant,
    /// The genotype's alleles other than the reference, in ascending order
    pub alleles: Vec<u32>,
    pub homozygous: bool,
    /// The index among the variants to phase, if it is one of them
    pub target: Option<usize>,
}

/// One base of a haplotype, or (base 0) the start of an allele.
#[derive(Clone, Debug)]
struct Node {
    base: u8,
    /// Its predecessors in `Locus::edges`
    edges: (u32, u32),
    deletion: i32,
    insertion: i32,
    extension: i32,
    /// Inserted bases differing from `base` get the insertion cost too (repeats of longer units)
    any_insertion: bool,
    /// The reference position of a reference base
    position: i64,
}

/// A variant to phase in a locus.
#[derive(Clone, Debug)]
struct Target {
    variant: usize,
    /// The reference stretch a read has to hold: the variant and the repeat it lies in
    span: (i64, i64),
    /// Start nodes of the alleles, by allele number
    markers: Vec<(u32, usize)>,
    /// Neither allele is the reference
    two_alternatives: bool,
}

#[derive(Clone, Debug)]
struct Locus {
    /// The window on the reference
    start: i64,
    end: i64,
    nodes: Vec<Node>,
    edges: Vec<u32>,
    targets: Vec<Target>,
    /// A single SNV outside repeats, `(reference base, alternative base)`: read off the read
    /// directly where its alignment has no gap
    plain: Option<(u8, u8)>,
}

/// The loci of a chromosome.
pub struct Loci {
    loci: Vec<Locus>,
    /// Longest window
    longest: i64,
    settings: LocalSettings,
}

/// An alignment as the detection needs it.
pub struct AlignedBases<'a> {
    pub start: i64,
    pub cigar: &'a [(u8, u32)],
    pub seq: &'a [u8],
    pub qual: &'a [u8],
}

/// Reusable memory of the alignment.
#[derive(Default)]
pub struct Workspace {
    forward: Vec<[i32; 3]>,
    backward: Vec<[i32; 3]>,
    without: Vec<[i32; 3]>,
}

/// Larger than any cost, and safe to add to.
const INFINITE: i32 = 1 << 28;
const M: usize = 0;
const I: usize = 1;
const D: usize = 2;

/// `[from, to)` extended by the tandem repeats (units of one to six bases, at least three of them
/// and four bases) that overlap or touch it, and by those that touch these.
fn extend_by_repeats(reference: &[u8], from: i64, to: i64) -> (i64, i64) {
    let len = reference.len() as i64;
    let (lowest, highest) = ((from - MAX_REPEAT).max(0), (to + MAX_REPEAT).min(len));
    let (mut start, mut end) = (from, to);
    loop {
        let before = (start, end);
        for unit in 1..=6i64 {
            // Position i continues a repeat if its base is that one unit further on.
            let continues =
                |i: i64| i >= lowest && i + unit < highest && reference[i as usize] == reference[(i + unit) as usize];
            let (from, to) = (start, end);
            let mut i = from - unit;
            while i <= to {
                if !continues(i) {
                    i += 1;
                    continue;
                }
                let mut first = i;
                while continues(first - 1) {
                    first -= 1;
                }
                while continues(i) {
                    i += 1;
                }
                let last = i + unit;
                if last - first >= (3 * unit).max(4) && last >= from && first <= to {
                    start = start.min(first);
                    end = end.max(last);
                }
            }
        }
        if (start, end) == before {
            return before;
        }
    }
}

/// For each base of `sequence`, how prone a gap at it is: the length of the run of equal bases it
/// lies in, or the number of units if it lies in a longer repeat of units of two to six bases, and
/// whether it is the latter.
///
/// Reads slip in a repeat of `n` units about as often as in a run of `n` equal bases (chr20, away
/// from called variants: 1.5% against 1.8% for four units of two bases, 5.7% against 7.3% for
/// seven, 2.6% for four units of three bases).
fn repeat_lengths(sequence: &[u8]) -> Vec<(u8, bool)> {
    let n = sequence.len();
    let mut lengths = vec![(1u8, false); n];
    for unit in 1..=6usize {
        let mut i = 0;
        while i + unit < n {
            let first = i;
            while i + unit < n && sequence[i] == sequence[i + unit] {
                i += 1;
            }
            let units = (i - first) / unit + 1;
            if i > first && (unit == 1 || units >= 3) {
                let units = units.min(usize::from(u8::MAX)) as u8;
                for length in &mut lengths[first..i + unit] {
                    if units > length.0 {
                        *length = (units, unit > 1);
                    }
                }
            }
            i += 1;
        }
    }
    lengths
}

/// A called allele without the bases it shares with the reference: `[start, end)` of the reference
/// replaced by `sequence`.
struct Detour {
    start: i64,
    end: i64,
    sequence: Vec<u8>,
    site: usize,
    allele: u32,
}

fn detour(site: usize, variant: &VcfVariant, allele: u32) -> Option<Detour> {
    let alternative = variant.alternative_alleles.get(allele as usize - 1)?;
    if alternative.is_empty() || !alternative.bytes().all(|b| b.is_ascii_alphabetic()) {
        return None; // symbolic, or a deletion spanning the site
    }
    let normalized = VcfVariant {
        position: variant.position,
        reference_allele: variant.reference_allele.to_ascii_uppercase(),
        alternative_alleles: vec![alternative.to_ascii_uppercase()],
    }
    .normalized();
    let start = i64::from(normalized.position);
    Some(Detour {
        start,
        end: start + normalized.reference_allele.len() as i64,
        sequence: normalized.alternative_alleles[0].clone().into_bytes(),
        site,
        allele,
    })
}

impl Loci {
    /// The loci of `sites` (in ascending order of position) that hold a variant to phase.
    /// `reference` is the chromosome's sequence in upper case.
    pub fn new(reference: &[u8], sites: &[CalledSite], settings: LocalSettings) -> Self {
        let len = reference.len() as i64;
        let mut detours: Vec<(i64, i64, Detour)> = sites
            .iter()
            .enumerate()
            .flat_map(|(i, site)| site.alleles.iter().filter_map(move |&a| detour(i, &site.variant, a)))
            .filter(|d| d.start >= 0 && d.end <= len)
            .map(|d| {
                let (start, end) = extend_by_repeats(reference, d.start, d.end);
                (start, end, d)
            })
            .collect();
        detours.sort_by_key(|&(start, _, ref d)| (start, d.start, d.site, d.allele));
        let mut loci = Vec::new();
        let mut group: Vec<(i64, i64, Detour)> = Vec::new();
        let mut group_end = 0;
        for d in detours {
            if !group.is_empty() && d.0 >= group_end + FLANK {
                loci.extend(Locus::new(reference, sites, std::mem::take(&mut group), &settings));
            }
            group_end = if group.is_empty() { d.1 } else { group_end.max(d.1) };
            group.push(d);
        }
        if !group.is_empty() {
            loci.extend(Locus::new(reference, sites, group, &settings));
        }
        let longest = loci.iter().map(|l| l.end - l.start).max().unwrap_or(0);
        Loci { loci, longest, settings }
    }

    /// The alleles of the variants to phase that `read` covers: (variant, allele, quality), with
    /// variants of which the read says nothing left out. The allele of a site with two alternative
    /// alleles is 0 for the first of them and 1 for the second.
    pub fn alleles(&self, read: &AlignedBases, workspace: &mut Workspace) -> Vec<(usize, usize, i32)> {
        let blocks = aligned_blocks(read);
        let mut found = Vec::new();
        let (Some(first), Some(last)) = (blocks.first(), blocks.last()) else { return found };
        let (from, to) = (first.0 + self.settings.read_end, last.0 + last.2 - self.settings.read_end);
        let mut i = self.loci.partition_point(|l| l.start < from - self.longest);
        while let Some(locus) = self.loci.get(i).filter(|l| l.start < to) {
            i += 1;
            if locus.end > from {
                locus.alleles(read, &blocks, (from, to), &self.settings, workspace, &mut found);
            }
        }
        found.sort_by_key(|&(variant, _, _)| variant);
        found
    }
}

/// The gapless stretches of an alignment: (reference start, read start, length).
fn aligned_blocks(read: &AlignedBases) -> Vec<(i64, usize, i64)> {
    let (mut position, mut offset) = (read.start, 0usize);
    let mut blocks: Vec<(i64, usize, i64)> = Vec::new();
    for &(op, length) in read.cigar {
        match op {
            0 | 7 | 8 => {
                match blocks.last_mut() {
                    // = and X operations beside each other are one stretch
                    Some(b) if b.0 + b.2 == position && b.1 + b.2 as usize == offset => b.2 += i64::from(length),
                    _ => blocks.push((position, offset, i64::from(length))),
                }
                position += i64::from(length);
                offset += length as usize;
            }
            1 | 4 => offset += length as usize,
            2 | 3 => position += i64::from(length),
            _ => {}
        }
    }
    blocks
}

/// The read offset at reference position `position` (that of the next aligned base if the read has
/// a gap there), and the length of the gapless stretch from it on.
fn offset_at(blocks: &[(i64, usize, i64)], position: i64) -> Option<(usize, i64)> {
    let i = blocks.partition_point(|b| b.0 + b.2 <= position);
    let &(start, offset, length) = blocks.get(i)?;
    let ahead = (position - start).max(0);
    Some((offset + ahead as usize, if position < start { 0 } else { length - ahead }))
}

impl Locus {
    fn new(
        reference: &[u8],
        sites: &[CalledSite],
        group: Vec<(i64, i64, Detour)>,
        settings: &LocalSettings,
    ) -> Option<Locus> {
        if !group.iter().any(|(_, _, d)| sites[d.site].target.is_some()) {
            return None;
        }
        let len = reference.len() as i64;
        let start = (group.iter().map(|g| g.0).min()? - FLANK).max(0);
        let end = (group.iter().map(|g| g.1).max()? + FLANK).min(len);
        let plain = match &group[..] {
            [(s, e, d)] if (*s, *e) == (d.start, d.end) && d.end - d.start == 1 && d.sequence.len() == 1 => {
                Some((reference[d.start as usize], d.sequence[0]))
            }
            _ => None,
        };
        let mut locus = Locus { start, end, nodes: Vec::new(), edges: Vec::new(), targets: Vec::new(), plain };
        for (s, e, d) in &group {
            let Some(variant) = sites[d.site].target else { continue };
            match locus.targets.iter_mut().find(|t| t.variant == variant) {
                Some(t) => t.span = (t.span.0.min(*s), t.span.1.max(*e)),
                None => locus.targets.push(Target {
                    variant,
                    span: (*s, *e),
                    markers: Vec::new(),
                    two_alternatives: sites[d.site].alleles.len() > 1,
                }),
            }
        }
        // Detours by start, insertions first: another allele can follow them at the same position.
        let mut detours: Vec<&Detour> = group.iter().map(|(_, _, d)| d).collect();
        detours.sort_by_key(|d| (d.start, d.end, d.site, d.allele));
        let window = &reference[start as usize..end as usize];
        let lengths = repeat_lengths(window);
        // Nodes after which the reference base at `start + i` comes
        let mut arrivals: Vec<Vec<u32>> = vec![Vec::new(); window.len() + 1];
        let source = locus.add_node(0, &[], (1, false), start, settings);
        arrivals[0].push(source);
        let mut next = detours.into_iter().peekable();
        for i in 0..=window.len() {
            let position = start + i as i64;
            let mut passable = true;
            while let Some(d) = next.next_if(|d| d.start == position) {
                let marker = locus.add_node(0, &arrivals[i], (1, false), position, settings);
                if let Some(t) = sites[d.site].target.and_then(|v| locus.targets.iter_mut().find(|t| t.variant == v)) {
                    t.markers.push((d.allele, marker as usize));
                }
                // Repeats of the allele with the reference around it
                let after = (d.end - start) as usize;
                let mut around = window[..i].to_vec();
                around.extend_from_slice(&d.sequence);
                around.extend_from_slice(&window[after..]);
                let around = repeat_lengths(&around);
                let mut node = marker;
                for (k, &base) in d.sequence.iter().enumerate() {
                    node = locus.add_node(base, &[node], around[i + k], position, settings);
                }
                if sites[d.site].homozygous && !settings.free_homozygous {
                    if after == i {
                        arrivals[i].clear();
                    } else {
                        passable = false;
                    }
                }
                arrivals[after].push(node);
            }
            if !passable {
                arrivals[i].clear();
            }
            let (base, length) = if i < window.len() { (window[i], lengths[i]) } else { (0, (1, false)) };
            let node = locus.add_node(base, &arrivals[i], length, position, settings);
            if i < window.len() {
                arrivals[i + 1].push(node);
            }
        }
        for t in &mut locus.targets {
            t.markers.sort_unstable();
        }
        locus.targets.retain(|t| t.markers.len() == if t.two_alternatives { 2 } else { 1 });
        (!locus.targets.is_empty()).then_some(locus)
    }

    fn add_node(
        &mut self,
        base: u8,
        after: &[u32],
        (length, any_insertion): (u8, bool),
        position: i64,
        settings: &LocalSettings,
    ) -> u32 {
        let from = self.edges.len() as u32;
        self.edges.extend_from_slice(after);
        let length = usize::from(length);
        self.nodes.push(Node {
            base,
            edges: (from, self.edges.len() as u32),
            deletion: DELETION[length.min(DELETION.len() - 1)],
            insertion: INSERTION[length.min(INSERTION.len() - 1)],
            extension: if any_insertion { settings.repeat_gap_extension } else { settings.gap_extension },
            any_insertion,
            position,
        });
        self.nodes.len() as u32 - 1
    }

    /// Adds what `read` says of the locus's variants to `found`; the read holds `[from, to)`.
    fn alleles(
        &self,
        read: &AlignedBases,
        blocks: &[(i64, usize, i64)],
        (from, to): (i64, i64),
        settings: &LocalSettings,
        workspace: &mut Workspace,
        found: &mut Vec<(usize, usize, i32)>,
    ) {
        let covered = |t: &Target| t.span.0 > from && t.span.1 < to;
        if !self.targets.iter().any(covered) {
            return;
        }
        let (first, last) = (self.start.max(from), self.end.min(to));
        let Some((begin, gapless)) = offset_at(blocks, first) else { return };
        let quality = |i: usize| read.qual.get(i).map_or(30, |&q| if q == u8::MAX { 30 } else { i32::from(q) });
        if let Some((reference, alternative)) = self.plain
            && gapless >= last - first
        {
            let t = &self.targets[0];
            let offset = begin + (t.span.0 - first) as usize;
            let base = read.seq[offset];
            let q = mismatch(quality(offset), settings).min(settings.max_quality);
            if q >= settings.min_quality && (base == reference || base == alternative) {
                found.push((t.variant, usize::from(base == alternative), q));
            }
            return;
        }
        let end = offset_at(blocks, last - 1).map_or(begin, |(offset, _)| offset + 1);
        if end <= begin {
            return;
        }
        let bases = &read.seq[begin..end];
        let costs: Vec<i32> = (begin..end).map(|i| mismatch(quality(i), settings)).collect();
        let stretch = Stretch::new(self, (first, last), bases, &costs);
        if stretch.cells() > MAX_CELLS {
            return;
        }
        let Workspace { forward, backward, without } = workspace;
        let best = stretch.forward(forward, None);
        if best >= INFINITE {
            return;
        }
        stretch.backward(backward);
        for t in self.targets.iter().filter(|t| covered(t)) {
            let (zero, one) = match t.markers[..] {
                [(_, first), (_, second)] => {
                    (stretch.through(first, forward, backward), stretch.through(second, forward, backward))
                }
                [(_, marker)] => {
                    let one = stretch.through(marker, forward, backward);
                    if one > best {
                        (best, one)
                    } else {
                        // The best path takes the allele: the best that does not
                        without.clear();
                        without.extend_from_slice(stretch.rows_before(marker, forward));
                        (stretch.forward(without, Some(marker)), one)
                    }
                }
                _ => continue,
            };
            if zero.min(one) >= INFINITE {
                continue;
            }
            let quality = (zero - one).abs().min(settings.max_quality);
            if quality >= settings.min_quality.max(1) {
                found.push((t.variant, usize::from(one < zero), quality));
            }
        }
    }
}

/// Larger alignments (reference bases times read bases) are not made; the read then has no opinion.
const MAX_CELLS: usize = 4_000_000;

/// The cost of a base that differs from the haplotype's: a third of the errors go to each base.
fn mismatch(quality: i32, settings: &LocalSettings) -> i32 {
    (quality + 5).min(settings.max_mismatch)
}

/// How far a path may be, in bases, from every path without gap errors.
const SLACK: i32 = 8;

/// A read's stretch and the part of a locus it is aligned to, from one end to the other.
struct Stretch<'a> {
    nodes: &'a [Node],
    edges: &'a [u32],
    /// The node after which paths start
    first: usize,
    /// The node before which they end
    last: usize,
    bases: &'a [u8],
    mismatch: &'a [i32],
    /// For each node from `first` on, the fewest and most read bases used after it (none if the
    /// first is larger: no path leads there)
    bands: Vec<(i32, i32)>,
}

impl<'a> Stretch<'a> {
    /// The paths from before the reference base at `window.0` to before the one at `window.1`.
    fn new(locus: &'a Locus, window: (i64, i64), bases: &'a [u8], mismatch: &'a [i32]) -> Self {
        // The last node of a position is its reference base.
        let reference_node = |position: i64| locus.nodes.partition_point(|n| n.position <= position) - 1;
        let first = if window.0 <= locus.start { 0 } else { reference_node(window.0 - 1) };
        let last = reference_node(window.1);
        let mut stretch =
            Stretch { nodes: &locus.nodes, edges: &locus.edges, first, last, bases, mismatch, bands: Vec::new() };
        stretch.bands = stretch.bands();
        stretch
    }

    fn bands(&self) -> Vec<(i32, i32)> {
        let n = self.bases.len() as i32;
        let size = self.last - self.first + 1;
        let own = |i: usize| i32::from(self.nodes[i].base != 0 && i != self.last);
        let mut before = vec![(INFINITE, -INFINITE); size];
        before[0] = (0, 0);
        for i in self.first + 1..=self.last {
            let (mut least, mut most) = (INFINITE, -INFINITE);
            for p in self.predecessors(i) {
                let (a, b) = before[p - self.first];
                (least, most) = (least.min(a), most.max(b));
            }
            if least < INFINITE {
                before[i - self.first] = (least + own(i), most + own(i));
            }
        }
        let mut after = vec![(INFINITE, -INFINITE); size];
        after[size - 1] = (0, 0);
        for i in (self.first + 1..=self.last).rev() {
            let (a, b) = after[i - self.first];
            if a >= INFINITE {
                continue;
            }
            for p in self.predecessors(i) {
                let known = &mut after[p - self.first];
                *known = (known.0.min(a + own(i)), known.1.max(b + own(i)));
            }
        }
        let (shortest, longest) = before[size - 1];
        let slack = SLACK + (n - longest).max(shortest - n).max(0);
        before
            .iter()
            .zip(&after)
            .map(|(b, a)| {
                if b.0 >= INFINITE || a.0 >= INFINITE {
                    (1, 0)
                } else {
                    (((b.0).max(n - a.1) - slack).max(0), ((b.1).min(n - a.0) + slack).min(n))
                }
            })
            .collect()
    }

    fn predecessors(&self, node: usize) -> impl Iterator<Item = usize> + '_ {
        let (from, to) = self.nodes[node].edges;
        self.edges[from as usize..to as usize].iter().map(|&p| p as usize).filter(|&p| p >= self.first)
    }

    fn width(&self) -> usize {
        self.bases.len() + 1
    }

    fn cells(&self) -> usize {
        (self.last - self.first) * self.width()
    }

    /// The columns of `node`'s band, or None if no path leads to it.
    fn band(&self, node: usize) -> Option<(usize, usize)> {
        let (low, high) = self.bands[node - self.first];
        (low <= high).then_some((low as usize, high as usize))
    }

    fn row(&self, node: usize) -> std::ops::Range<usize> {
        let at = (node - self.first) * self.width();
        at..at + self.width()
    }

    fn rows_before<'r>(&self, node: usize, rows: &'r [[i32; 3]]) -> &'r [[i32; 3]] {
        &rows[..self.row(node).start]
    }

    /// The cost of inserting read base `q` after `node`.
    fn insertion(&self, node: &Node, q: usize) -> i32 {
        if node.any_insertion || node.base == self.bases[q] { node.insertion } else { INSERTION[1] }
    }

    /// Fills `rows[node][q]` with the least cost of a path up to and with `node` that has used `q`
    /// read bases, by its last step (`M`, `I` or `D`); returns the least cost of a whole path.
    /// With `without`, no path takes that node, and `rows` holds the rows before it already.
    fn forward(&self, rows: &mut Vec<[i32; 3]>, without: Option<usize>) -> i32 {
        let from = match without {
            Some(node) => node,
            None => {
                rows.clear();
                self.first
            }
        };
        rows.resize(self.cells(), [INFINITE; 3]);
        if without.is_none() {
            rows[0][M] = 0;
        }
        for i in from.max(self.first + 1)..self.last {
            if without == Some(i) {
                continue;
            }
            let Some((low, high)) = self.band(i) else { continue };
            let node = &self.nodes[i];
            let (known, row) = rows.split_at_mut(self.row(i).start);
            let row = &mut row[..self.width()];
            for p in self.predecessors(i) {
                let previous = &known[self.row(p)];
                if node.base == 0 {
                    for (to, from) in row[low..=high].iter_mut().zip(&previous[low..=high]) {
                        for state in [M, I, D] {
                            to[state] = to[state].min(from[state]);
                        }
                    }
                    continue;
                }
                for (to, from) in row[low..=high].iter_mut().zip(&previous[low..=high]) {
                    to[D] = to[D].min(from[M].min(from[I]) + node.deletion).min(from[D] + node.extension);
                }
                let low = low.max(1);
                if low > high {
                    continue;
                }
                let read = self.bases[low - 1..high].iter().zip(&self.mismatch[low - 1..high]);
                for ((to, from), (&base, &mismatch)) in
                    row[low..=high].iter_mut().zip(&previous[low - 1..high]).zip(read)
                {
                    let cost = if base == node.base { 0 } else { mismatch };
                    to[M] = to[M].min(from[M].min(from[I]).min(from[D]) + cost);
                }
            }
            if node.base != 0 {
                for q in low.max(1)..=high {
                    let left = row[q - 1];
                    let open = left[M].min(left[D]) + self.insertion(node, q - 1);
                    row[q][I] = open.min(left[I] + node.extension);
                }
            }
        }
        let n = self.bases.len();
        self.predecessors(self.last)
            .filter(|&p| without != Some(p))
            .map(|p| rows[self.row(p)][n].into_iter().min().unwrap_or(INFINITE))
            .min()
            .unwrap_or(INFINITE)
    }

    /// Fills `rows[node][q]` with the least cost of the rest of a path that has taken `node` and
    /// used `q` read bases, by its last step.
    fn backward(&self, rows: &mut Vec<[i32; 3]>) {
        rows.clear();
        rows.resize(self.cells(), [INFINITE; 3]);
        let n = self.bases.len();
        for p in self.predecessors(self.last) {
            rows[self.row(p)][n] = [0; 3];
        }
        for i in (self.first + 1..self.last).rev() {
            let Some((low, high)) = self.band(i) else { continue };
            let node = &self.nodes[i];
            let (before, row) = rows.split_at_mut(self.row(i).start);
            let row = &mut row[..self.width()];
            if node.base != 0 {
                for q in (low..high).rev() {
                    let next = row[q + 1][I];
                    let open = next + self.insertion(node, q);
                    row[q][M] = row[q][M].min(open);
                    row[q][D] = row[q][D].min(open);
                    row[q][I] = row[q][I].min(next + node.extension);
                }
            }
            for p in self.predecessors(i) {
                let previous = &mut before[self.row(p)];
                if node.base == 0 {
                    for (to, from) in previous[low..=high].iter_mut().zip(&row[low..=high]) {
                        for state in [M, I, D] {
                            to[state] = to[state].min(from[state]);
                        }
                    }
                    continue;
                }
                for (to, from) in previous[low..=high].iter_mut().zip(&row[low..=high]) {
                    let open = from[D] + node.deletion;
                    to[M] = to[M].min(open);
                    to[I] = to[I].min(open);
                    to[D] = to[D].min(from[D] + node.extension);
                }
                let low = low.max(1);
                if low > high {
                    continue;
                }
                let read = self.bases[low - 1..high].iter().zip(&self.mismatch[low - 1..high]);
                for ((to, from), (&base, &mismatch)) in
                    previous[low - 1..high].iter_mut().zip(&row[low..=high]).zip(read)
                {
                    let cost = from[M] + if base == node.base { 0 } else { mismatch };
                    for state in [M, I, D] {
                        to[state] = to[state].min(cost);
                    }
                }
            }
        }
    }

    /// The least cost of a path that takes `node`.
    fn through(&self, node: usize, forward: &[[i32; 3]], backward: &[[i32; 3]]) -> i32 {
        if node <= self.first || node >= self.last {
            return INFINITE;
        }
        let row = self.row(node);
        forward[row.clone()]
            .iter()
            .zip(&backward[row])
            .flat_map(|(f, b)| (0..3).map(move |state| f[state] + b[state]))
            .min()
            .map_or(INFINITE, |cost| cost.min(INFINITE))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn site(position: i32, reference: &str, alternatives: &[&str], target: Option<usize>) -> CalledSite {
        CalledSite {
            variant: VcfVariant {
                position,
                reference_allele: reference.into(),
                alternative_alleles: alternatives.iter().map(|a| a.to_string()).collect(),
            },
            alleles: (1..=alternatives.len() as u32).collect(),
            homozygous: false,
            target,
        }
    }

    const LEFT: &str = "GATCCGATTACAGGCATGAGCCACT";
    const RIGHT: &str = "GCAGACTCAGTCACGTCAAGTCCAG";

    /// What a read with sequence `read`, aligned without gaps from the start, says.
    fn alleles(reference: &str, sites: &[CalledSite], read: &str, cigar: &[(u8, u32)]) -> Vec<(usize, usize, i32)> {
        let loci = Loci::new(reference.as_bytes(), sites, LocalSettings::default());
        let qual = vec![40; read.len()];
        let bases = AlignedBases { start: 0, cigar, seq: read.as_bytes(), qual: &qual };
        loci.alleles(&bases, &mut Workspace::default())
    }

    fn calls(found: &[(usize, usize, i32)]) -> Vec<(usize, usize)> {
        found.iter().map(|&(v, a, _)| (v, a)).collect()
    }

    #[test]
    fn repeats_are_found_from_any_place() {
        let reference = b"GATCCGACACACACACATTTTTTGACCA";
        for at in 6..17 {
            assert_eq!(extend_by_repeats(reference, at, at + 1), (6, 23), "from {at}");
        }
        assert_eq!(extend_by_repeats(reference, 20, 21), (17, 23));
        assert_eq!(extend_by_repeats(reference, 2, 3), (2, 3));
        assert_eq!(
            repeat_lengths(b"GACACATTTTC").iter().map(|l| l.0).collect::<Vec<_>>(),
            [1, 1, 1, 1, 1, 1, 4, 4, 4, 4, 1]
        );
    }

    #[test]
    fn a_neighbouring_deletion_does_not_decide_a_base() {
        // Haplotype 1 has a T less before the T>A, haplotype 2 the A one base later.
        let reference = format!("{LEFT}CTTTTTTTTTT{RIGHT}");
        let sites = [site(25, "CT", &["C"], Some(0)), site(29, "T", &["A"], Some(1)), site(30, "T", &["A"], Some(2))];
        let first = format!("{LEFT}CTTTATTTTT{RIGHT}"); // the deletion and the second A
        let found = alleles(&reference, &sites, &first, &[(0, 26), (2, 1), (0, 34)]);
        assert_eq!(calls(&found), [(0, 1), (1, 0), (2, 1)]);
        let second = format!("{LEFT}CTTTATTTTTT{RIGHT}"); // only the first A
        let found = alleles(&reference, &sites, &second, &[(0, 61)]);
        assert_eq!(calls(&found), [(0, 0), (1, 1), (2, 0)]);
    }

    #[test]
    fn two_alternative_alleles_are_told_apart() {
        let reference = format!("{LEFT}CTTTTTTTT{RIGHT}");
        let sites = [site(25, "CTT", &["C", "CT"], Some(0))];
        for (removed, allele) in [(2, 0), (1, 1)] {
            let read = format!("{LEFT}C{}{RIGHT}", &"TTTTTTTT"[removed..]);
            let found = alleles(&reference, &sites, &read, &[(0, 26), (2, removed as u32), (0, 33 - removed as u32)]);
            assert_eq!(calls(&found), [(0, allele)]);
        }
    }

    #[test]
    fn a_third_base_or_a_poor_one_is_no_opinion() {
        let reference = format!("{LEFT}C{RIGHT}");
        let sites = [site(25, "C", &["G"], Some(0))];
        let read = |base: &str| format!("{LEFT}{base}{RIGHT}");
        assert_eq!(calls(&alleles(&reference, &sites, &read("C"), &[(0, 51)])), [(0, 0)]);
        assert_eq!(calls(&alleles(&reference, &sites, &read("G"), &[(0, 51)])), [(0, 1)]);
        assert_eq!(calls(&alleles(&reference, &sites, &read("T"), &[(0, 51)])), []);
        // The same through the alignment, where the read has a gap nearby
        let gapped = format!("{LEFT}G{}{}", &RIGHT[..5], &RIGHT[6..]);
        assert_eq!(calls(&alleles(&reference, &sites, &gapped, &[(0, 31), (2, 1), (0, 19)])), [(0, 1)]);
        // A read that ends beside the variant does not hold it
        assert_eq!(calls(&alleles(&reference, &sites, &read("G")[..26], &[(0, 26)])), []);
    }

    /// The least cost of aligning `read` to `haplotype` from end to end, computed the plain way.
    fn cost(haplotype: &[u8], read: &[u8]) -> i32 {
        let lengths = repeat_lengths(haplotype);
        let settings = LocalSettings::default();
        let (h, r) = (haplotype.len(), read.len());
        let mut rows = vec![vec![[INFINITE; 3]; r + 1]; h + 1];
        rows[0][0][M] = 0;
        for i in 1..=h {
            let (length, any) = lengths[i - 1];
            let length = usize::from(length).min(20);
            let extension = if any { settings.repeat_gap_extension } else { settings.gap_extension };
            for q in 0..=r {
                let up = rows[i - 1][q];
                rows[i][q][D] = (up[M].min(up[I]) + DELETION[length]).min(up[D] + extension);
                if q > 0 {
                    let least = rows[i - 1][q - 1].into_iter().min().unwrap();
                    rows[i][q][M] = least + if haplotype[i - 1] == read[q - 1] { 0 } else { 40 };
                    let left = rows[i][q - 1];
                    let same = any || haplotype[i - 1] == read[q - 1];
                    let open = if same { INSERTION[length] } else { INSERTION[1] };
                    rows[i][q][I] = (left[M].min(left[D]) + open).min(left[I] + extension);
                }
            }
        }
        rows[h][r].into_iter().min().unwrap()
    }

    #[test]
    fn paths_cost_as_the_haplotypes_they_spell() {
        // Substitutions do not change the repeats of the bases beside them here.
        let reference = format!("{LEFT}ACGTCAGCTGACTAG{RIGHT}");
        let sites = [
            site(27, "G", &["A"], Some(0)),
            site(30, "AGC", &["A"], Some(1)),
            site(32, "C", &["A"], Some(2)),
            site(35, "A", &["AGCT"], Some(3)),
        ];
        let loci = Loci::new(reference.as_bytes(), &sites, LocalSettings::default());
        assert_eq!(loci.loci.len(), 1);
        let locus = &loci.loci[0];
        let haplotype = |c: bool, middle: usize, insertion: bool| {
            format!(
                "{LEFT}AC{}TC{}TGA{}CTAG{RIGHT}",
                if c { "A" } else { "G" },
                ["AGC", "A", "AGA"][middle],
                if insertion { "GCT" } else { "" }
            )
        };
        let window =
            |s: String| s.as_bytes()[locus.start as usize..s.len() - (reference.len() - locus.end as usize)].to_vec();
        let reads = [
            haplotype(true, 1, false),
            haplotype(false, 2, true),
            haplotype(false, 0, false).replace("GACTAG", "GCTAG"),
        ];
        for read in reads {
            let read = window(read);
            let costs = vec![40; read.len()];
            let stretch = Stretch::new(locus, (locus.start, locus.end), &read, &costs);
            let (mut forward, mut backward) = (Vec::new(), Vec::new());
            let best = stretch.forward(&mut forward, None);
            stretch.backward(&mut backward);
            let mut least = [[INFINITE; 2]; 4];
            for (c, middle, insertion) in (0..12).map(|i| (i % 2 == 1, i / 2 % 3, i / 6 == 1)) {
                let cost = cost(&window(haplotype(c, middle, insertion)), &read);
                for (variant, allele) in [(0, c), (1, middle == 1), (2, middle == 2), (3, insertion)] {
                    let known = &mut least[variant][usize::from(allele)];
                    *known = cost.min(*known);
                }
            }
            for t in &locus.targets {
                let marker = t.markers[0].1;
                assert_eq!(stretch.through(marker, &forward, &backward), least[t.variant][1], "variant {}", t.variant);
                let mut without = stretch.rows_before(marker, &forward).to_vec();
                assert_eq!(stretch.forward(&mut without, Some(marker)), least[t.variant][0], "variant {}", t.variant);
                assert_eq!(best, least[t.variant][0].min(least[t.variant][1]));
            }
        }
    }
}

//! Calls that cannot all be true, as they overlap and leave the genome more than two versions of
//! a base, and the likeliest genotypes that can (DeepVariant's `haplotypes`).

use crate::calls::{Call, Filter, genotypes};
use crate::math::{log10_sum_exp, normalize_log10};

/// Overlapping calls whose genotypes are tried together at most.
const MAX_CALLS: usize = 12;

/// Changes the genotypes of overlapping `calls`, which are in order, where they contradict each
/// other and there is a clear way out.
pub fn resolve(calls: &mut [Call]) {
    let mut variants: Vec<&mut Call> = calls.iter_mut().filter(|call| call.genotype != [0, 0]).collect();
    let mut rest = &mut variants[..];
    while let Some(first) = rest.first() {
        let mut end = first.end();
        let overlapping = |call: &&&mut Call| {
            let overlaps = call.start < end;
            end = end.max(call.end());
            overlaps
        };
        let len = 1 + rest[1..].iter().take_while(overlapping).count();
        let (group, others) = rest.split_at_mut(len);
        resolve_group(group);
        rest = others;
    }
}

/// Gives `calls` the genotypes that are the likeliest together, if each is also the likeliest for
/// its call over all the genotypes the others may have.
fn resolve_group(calls: &mut [&mut Call]) {
    // The calls over each call's first base: some base has the most versions of all, and the first
    // base of a call is one such.
    let over: Vec<Vec<usize>> = calls
        .iter()
        .map(|at| (0..calls.len()).filter(|&i| (calls[i].start..calls[i].end()).contains(&at.start)).collect())
        .collect();
    let fits = |counts: &[u8]| over.iter().all(|over| over.iter().map(|&i| counts[i]).sum::<u8>() <= 2);
    let counts: Vec<u8> =
        calls.iter().map(|call| call.genotype.iter().filter(|&&allele| allele > 0).count() as u8).collect();
    if fits(&counts) || calls.len() > MAX_CALLS {
        return;
    }

    let options: Vec<[Vec<[u8; 2]>; 3]> = calls.iter().map(|call| by_alternates(call.alternates.len())).collect();
    // For each call and genotype, how likely every set of genotypes with it is.
    let mut likelihoods: Vec<Vec<Vec<f64>>> =
        calls.iter().map(|call| vec![Vec::new(); call.likelihoods.len()]).collect();
    let mut best: Option<(f64, Vec<[u8; 2]>)> = None;
    each_combination(&vec![3; calls.len()], |counts| {
        let counts: Vec<u8> = counts.iter().map(|&count| count as u8).collect();
        if !fits(&counts) {
            return;
        }
        let options: Vec<&[[u8; 2]]> = options.iter().zip(&counts).map(|(o, &n)| &o[usize::from(n)][..]).collect();
        let lens: Vec<usize> = options.iter().map(|options| options.len()).collect();
        each_combination(&lens, |chosen| {
            let genotypes = || options.iter().zip(chosen).map(|(options, &i)| options[i]);
            let likelihood = calls.iter().zip(genotypes()).map(|(call, g)| call.likelihoods[index(g)]).sum();
            if best.as_ref().is_none_or(|(most, _)| likelihood > *most) {
                best = Some((likelihood, genotypes().collect()));
            }
            for (sums, genotype) in likelihoods.iter_mut().zip(genotypes()) {
                sums[index(genotype)].push(likelihood);
            }
        });
    });

    let Some((_, best)) = best else { return };
    let scaled: Vec<Vec<f64>> = likelihoods
        .iter()
        .map(|sums| {
            let mut scaled: Vec<f64> = sums.iter().map(|likelihoods| log10_sum_exp(likelihoods)).collect();
            normalize_log10(&mut scaled);
            scaled
        })
        .collect();
    let alone =
        |scaled: &Vec<f64>| (1..scaled.len()).fold(0, |best, i| if scaled[i] > scaled[best] { i } else { best });
    if scaled.iter().zip(&best).any(|(scaled, &genotype)| alone(scaled) != index(genotype)) {
        return;
    }
    for ((call, genotype), likelihoods) in calls.iter_mut().zip(best).zip(scaled) {
        call.genotype = genotype;
        call.likelihoods = likelihoods;
        call.filter = Filter::of(genotype);
    }
}

/// The genotypes with none, one and two of `count` alternate alleles.
fn by_alternates(count: usize) -> [Vec<[u8; 2]>; 3] {
    let mut by_alternates: [Vec<[u8; 2]>; 3] = Default::default();
    for genotype in genotypes(count) {
        by_alternates[genotype.iter().filter(|&&allele| allele > 0).count()].push(genotype);
    }
    by_alternates.iter_mut().for_each(|genotypes| genotypes.sort_unstable());
    by_alternates
}

/// The place of a genotype, the lower allele first, in VCF's order.
fn index([first, second]: [u8; 2]) -> usize {
    let second = usize::from(second);
    second * (second + 1) / 2 + usize::from(first)
}

/// Calls `visit` with every choice of a number below each of `lens`, the last changing fastest.
fn each_combination(lens: &[usize], mut visit: impl FnMut(&[usize])) {
    let mut chosen = vec![0; lens.len()];
    loop {
        visit(&chosen);
        let Some(next) = (0..lens.len()).rfind(|&i| chosen[i] + 1 < lens[i]) else { return };
        chosen[next] += 1;
        chosen[next + 1..].fill(0);
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;
    use crate::calls::Model;

    /// A call of `len` bases from `start`, and what else a row of the cases says of it.
    fn call(start: u32, len: usize, alternates: usize, genotype: &str, likelihoods: &str) -> Call {
        let genotype: Vec<u8> = genotype.split(',').map(|allele| allele.parse().expect("an allele")).collect();
        let bits = |bits| f64::from_bits(u64::from_str_radix(bits, 16).expect("a float's bits"));
        let genotype = [genotype[0], genotype[1]];
        Call {
            start,
            reference: vec![b'A'; len],
            alternates: (1..=alternates).map(|len| vec![b'C'; len]).collect(),
            genotype,
            phased: false,
            phase_set: None,
            genotype_quality: 30,
            quality: 30.0,
            filter: Filter::of(genotype),
            depth: 30,
            allele_depths: vec![10; alternates + 1],
            likelihoods: likelihoods.split(',').map(bits).collect(),
            model: Model::Small,
            in_phased_partition: false,
            starts_block: false,
        }
    }

    /// Random groups of calls, as DeepVariant's own code resolves them (`conflict_cases.py`).
    /// `SNV_DV_CONFLICT_CASES` names a file with more.
    #[test]
    fn overlaps_are_resolved_as_deepvariant_does() {
        let more = std::env::var_os("SNV_DV_CONFLICT_CASES").map(PathBuf::from);
        let few = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/conflicts.tsv");
        let cases = std::fs::read_to_string(more.unwrap_or(few)).expect("the cases");
        let rows: Vec<Vec<&str>> = cases.lines().map(|line| line.split('\t').collect()).collect();
        let mut changed = 0;
        for group in rows.chunk_by(|a, b| a[0] == b[0]) {
            let calls = |genotype: usize| -> Vec<Call> {
                let field = |row: &[&str], i: usize| row[i].parse::<u32>().expect("a number");
                group
                    .iter()
                    .map(|row| {
                        let (start, len, alternates) = (field(row, 1), field(row, 2), field(row, 3));
                        call(start, len as usize, alternates as usize, row[genotype], row[genotype + 1])
                    })
                    .collect()
            };
            let (before, after) = (calls(4), calls(6));
            let mut resolved = before.clone();
            resolve(&mut resolved);
            assert_eq!(resolved, after, "group {}", group[0][0]);
            changed += usize::from(before != after);
        }
        assert!(changed > 10, "{changed} groups change");
    }
}

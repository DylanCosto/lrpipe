//! How often the alleles that reads are given agree with a known phasing, without phasing them.
//!
//! `allele_agreement CALLS.vcf.gz TRUTH.vcf.gz READS.bam REFERENCE.fa CHROMOSOME whatshap|local
//! [THREADS [OBSERVATIONS.tsv]]` prints, per type of variant, the observations, the share that
//! disagrees, and the variants whose observations taken together contradict the known phasing.
//!
//! A read's haplotype is that of the truth's SNVs with no other call within 50 bases, by the
//! aligned base alone, so it does not depend on the way of detecting alleles under test: at least
//! three, nine in ten of them agreeing. For variants that are not in the truth, the haplotype that
//! more observations give the alternative allele is taken as right.
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::sync::Arc;

use anyhow::{Context, Result, bail};
use lrpipe_phase::bam::BamReader;
use lrpipe_phase::core::read::ReadSet;
use lrpipe_phase::phase::ReferenceCache;
use lrpipe_phase::variants::{ReadSetError, ReadSetReader, called_sites, with_two_alleles};
use lrpipe_phase::vcf::{VariantTable, VcfReader, VcfVariant};

fn table(path: &str, chromosome: &str, mav: bool) -> Result<VariantTable> {
    let mut reader = VcfReader::open_with(path, false, true, None)?.with_mav(mav);
    while let Some(table) = reader.next_table()? {
        if table.chromosome == chromosome {
            return Ok(table);
        }
    }
    bail!("{chromosome} is not in {path}")
}

/// Observations and weights for the known allele, and against it.
#[derive(Default, Clone, Copy)]
struct Votes {
    reads: [u32; 2],
    weight: [u64; 2],
    /// Bits by which the qualities, taken as probabilities, tell the haplotype, for either answer
    bits: [f64; 2],
}

fn kind(variant: &VcfVariant, distance: i32, reference: &[u8]) -> String {
    let alternative = &variant.alternative_alleles[0];
    let at = variant.position as usize;
    let run = |i: usize| {
        let base = reference[i];
        let left = reference[..i].iter().rev().take_while(|&&b| b == base).count();
        left + reference[i..].iter().take_while(|&&b| b == base).count()
    };
    let near = if distance <= 10 { "near" } else { "alone" };
    if variant.alternative_alleles.len() > 1 {
        "multi-ALT".into()
    } else if variant.is_snv() {
        let run = run(at - 1).max(run(at + 1));
        format!("SNV {near}{}", if run >= 5 { " run>=5" } else { "" })
    } else {
        let run = run(at + 1);
        let size = variant.reference_allele.len().abs_diff(alternative.len());
        let size = if size == 1 {
            "1"
        } else if size <= 5 {
            "2-5"
        } else {
            ">5"
        };
        format!("indel {size} {near}{}", if run >= 5 { " run>=5" } else { "" })
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [calls, truth, bam, fasta, chromosome, way, rest @ ..] = &args[..] else { bail!("see the source for usage") };
    let threads = rest.first().map_or(Ok(6), |t| t.parse())?;
    let mut fasta = ReferenceCache::open(fasta)?;
    let reference = fasta.get(chromosome)?;
    let called = table(calls, chromosome, true)?;
    let truth = table(truth, chromosome, false)?;
    let sample = called.samples[0].clone();
    let mut phasable = called.clone();
    let _ = with_two_alleles(&mut phasable, way == "local");
    let fixed = phasable.genotypes[0]
        .iter()
        .enumerate()
        .filter(|(_, g)| g.is_none() || g.is_homozygous())
        .map(|(i, _)| i)
        .collect();
    phasable.remove_rows_by_index(&fixed);

    // The known allele of haplotype 0 at each position
    let known: HashMap<i32, (&VcfVariant, i32)> = truth
        .variants
        .iter()
        .zip(&truth.phases[0])
        .filter_map(|(v, p)| Some((v.position, (v, p.as_ref()?.phase[0]? as i32))))
        .collect();
    let positions: Vec<i32> = called
        .variants
        .iter()
        .zip(&called.genotypes[0])
        .filter(|(_, g)| g.get_index() > 0)
        .map(|(v, _)| v.position)
        .collect();
    let distance = |position: i32| {
        let i = positions.partition_point(|&p| p < position);
        let left = i.checked_sub(1).map(|j| position - positions[j]);
        let right = positions[i..].iter().find(|&&p| p > position).map(|p| p - position);
        left.into_iter().chain(right).min().unwrap_or(i32::MAX)
    };
    let plain: Vec<(i32, u8, u8, i32)> = phasable
        .variants
        .iter()
        .filter(|v| v.is_snv() && distance(v.position) > 50)
        .filter_map(|v| known.get(&v.position).filter(|(t, _)| *t == v))
        .map(|(v, a)| (v.position, v.reference_allele.as_bytes()[0], v.alternative_alleles[0].as_bytes()[0], *a))
        .collect();

    let mapq = std::env::var("MAPQ").map_or(Ok(20), |m| m.parse())?;
    let mut votes: HashMap<Vec<u8>, [u32; 2]> = HashMap::new();
    let mut reader = BamReader::open(std::slice::from_ref(bam), None, 4)?;
    reader
        .for_each(chromosome, None, |_, rec| {
            if rec.is_secondary() || rec.is_unmapped() || rec.is_supplementary() || i32::from(rec.mapq()) < mapq {
                return Ok(());
            }
            let (mut position, mut offset) = (rec.pos(), 0usize);
            let mut next = plain.partition_point(|p| i64::from(p.0) < position);
            let seq = rec.seq();
            let mut votes_of_read = [0; 2];
            for (op, length) in rec.cigar().iter() {
                let length = i64::from(length);
                let (r, q) = (matches!(op, 0 | 2 | 3 | 7 | 8), matches!(op, 0 | 1 | 4 | 7 | 8));
                while let Some(&(p, reference, alternative, allele)) = plain.get(next)
                    && r
                    && i64::from(p) < position + length
                {
                    next += 1;
                    if q {
                        let base = seq[offset + (i64::from(p) - position) as usize];
                        if base == reference || base == alternative {
                            votes_of_read[usize::from(i32::from(base == alternative) != allele)] += 1;
                        }
                    }
                }
                position += if r { length } else { 0 };
                offset += if q { length as usize } else { 0 };
            }
            votes.insert(rec.qname().to_vec(), votes_of_read);
            Ok(())
        })
        .map_err(|e| anyhow::anyhow!("{e:?}"))?;
    let haplotype = |name: &str| {
        let &[a, b] = votes.get(name.as_bytes())?;
        (a + b >= 3 && 10 * a.max(b) >= 9 * (a + b)).then_some(i32::from(b > a))
    };

    let mut reader = ReadSetReader::new(std::slice::from_ref(bam), None, mapq, false, 100_000, 4)?;
    reader.set_detection_pool(Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?));
    let start = std::time::Instant::now();
    let reads: Result<ReadSet, ReadSetError> = if way == "local" {
        let sites = called_sites(&called, &sample, &phasable.variants);
        reader.read_by_local_haplotypes(chromosome, &phasable.variants, None, 0, reference, &sites)
    } else {
        reader.read(chromosome, &phasable.variants, None, 0, Some(reference))
    };
    let Ok(reads) = reads else { bail!("reading alleles failed") };
    eprintln!("{} reads in {:.1} s", reads.len(), start.elapsed().as_secs_f64());

    let index: HashMap<i32, usize> = phasable.variants.iter().enumerate().map(|(i, v)| (v.position, i)).collect();
    let mut variants = vec![Votes::default(); phasable.len()];
    let mut by_quality: BTreeMap<(bool, u32), [u64; 2]> = BTreeMap::new();
    let mut observations = Vec::new();
    let mut labelled = 0;
    for read in reads.iter() {
        let Some(haplotype) = haplotype(&read.name) else { continue };
        labelled += 1;
        for v in &read.variants {
            let i = index[&v.position];
            let expected = known.get(&v.position).filter(|(t, _)| **t == phasable.variants[i]);
            // For variants outside the truth: does the read's haplotype have the allele 1?
            let against = usize::from((v.allele ^ haplotype) != expected.map_or(0, |(_, a)| *a));
            variants[i].reads[against] += 1;
            variants[i].weight[against] += u64::from(v.quality);
            let odds = 10f64.powf(f64::from(v.quality) / 10.0);
            variants[i].bits[against] += 1.0 - (1.0 + 1.0 / odds).log2();
            variants[i].bits[1 - against] += 1.0 - (1.0 + odds).log2();
            observations.push((i, against, v.quality, expected.is_some()));
        }
    }
    let mut table: BTreeMap<(bool, String), [f64; 7]> = BTreeMap::new();
    let mut out = rest.get(1).map(std::fs::File::create).transpose()?.map(std::io::BufWriter::new);
    let mut flipped = vec![false; variants.len()];
    for (i, votes) in variants.iter().enumerate() {
        let v = &phasable.variants[i];
        let expected = known.get(&v.position).is_some_and(|(t, _)| *t == v);
        flipped[i] = !expected && votes.weight[1] > votes.weight[0];
        let f = usize::from(flipped[i]);
        let kind = kind(v, distance(v.position), reference);
        let (w, l) = (votes.weight[f], votes.weight[1 - f]);
        let row = table.entry((expected, kind.clone())).or_default();
        row[0] += 1.0;
        row[1] += f64::from(votes.reads[0] + votes.reads[1]);
        row[2] += f64::from(votes.reads[1 - f]);
        row[3] += f64::from(u8::from(expected && l >= w && l > 0));
        row[4] += f64::from(u8::from(votes.reads == [0, 0]));
        row[5] += f64::from(u8::from(w + l > 0 && 4 * w < 5 * l.max(1) * 3));
        row[6] += (w + l) as f64;
        if let Some(out) = &mut out {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}",
                v.position + 1,
                v.reference_allele,
                v.alternative_alleles.join(","),
                kind,
                if expected { "truth" } else { "." },
                votes.reads[f],
                votes.reads[1 - f],
                w,
                l,
                votes.bits[f]
            )?;
        }
    }
    for (i, against, quality, expected) in observations {
        let wrong = usize::from((against == 1) != flipped[i]);
        by_quality.entry((expected, quality.min(200) / 5 * 5)).or_default()[wrong] += 1;
    }
    println!("{labelled} reads with a known haplotype of {}", reads.len());
    println!("in_truth\tkind\tvariants\tobs/variant\tdisagree%\twrong\tnone\tunsure(<79% of weight)");
    for ((expected, kind), row) in &table {
        println!(
            "{expected}\t{kind}\t{}\t{:.1}\t{:.3}\t{}\t{}\t{}",
            row[0],
            row[1] / row[0],
            100.0 * row[2] / row[1].max(1.0),
            row[3],
            row[4],
            row[5]
        );
    }
    println!("in_truth\tquality\tobservations\tdisagree%\tphred");
    for ((expected, quality), [right, wrong]) in by_quality {
        let share = (wrong as f64 + 0.5) / (right + wrong + 1) as f64;
        println!("{expected}\t{quality}\t{}\t{:.3}\t{:.1}", right + wrong, 100.0 * share, -10.0 * share.log10());
    }
    out.map(|mut o| o.flush()).transpose().context("writing the observations")?;
    Ok(())
}

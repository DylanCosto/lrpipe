//! Writes what each stage of calling finds as text, for comparison with what DeepVariant's own
//! stages find (`dump_stages.py`).
//!
//! usage: stages READS REFERENCE SMALL_MODEL CONTIG START END OUTPUT_PREFIX [DIPLOID_FROM]
//!
//! With DIPLOID_FROM the genome has one copy of the contig's bases before that one.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use lrpipe_reads::{IndexedReads, Reference};
use md5::{Digest as _, Md5};
use snv_deepvariant::alleles::{AlleleCounts, AlleleSet, Candidate, Supports};
use snv_deepvariant::gvcf;
use snv_deepvariant::phasing;
use snv_deepvariant::pileup::{Drawn, IMAGE_BYTES, Images, ROW_BYTES};
use snv_deepvariant::reads::{PartitionReads, Reads};
use snv_deepvariant::regions::{CalledContig, Interval};
use snv_deepvariant::small_model::{self, Encoder};
use snv_infer::SmallModel;

/// A number as Python's `repr` writes it.
fn repr(x: f64) -> String {
    let text = format!("{x:?}");
    let magnitude = x.abs();
    if x == 0.0 || (1e-4..1e16).contains(&magnitude) {
        return text;
    }
    let text = format!("{x:e}");
    let (digits, exponent) = text.split_once('e').expect("an exponent");
    let (sign, exponent) = exponent.strip_prefix('-').map_or(('+', exponent), |e| ('-', e));
    format!("{digits}e{sign}{exponent:0>2}")
}

fn join<T: ToString>(items: impl IntoIterator<Item = T>, separator: &str) -> String {
    items.into_iter().map(|x| x.to_string()).collect::<Vec<_>>().join(separator)
}

fn text(bases: &[u8]) -> &str {
    std::str::from_utf8(bases).expect("bases are ASCII")
}

fn key(reads: &PartitionReads<'_>, i: usize) -> String {
    let read = reads.get(i);
    format!("{}/{}", String::from_utf8_lossy(read.name), read.number)
}

fn support(out: &mut impl Write, n: usize, reads: &PartitionReads<'_>, c: &Candidate) -> std::io::Result<()> {
    let mut alleles: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut reference = Vec::new();
    for s in &c.support {
        let line = format!(
            "{},{},{},{},{}",
            key(reads, s.read as usize),
            u8::from(s.low_quality),
            s.mapping_quality,
            s.quality,
            u8::from(s.reverse)
        );
        match s.allele {
            Supports::Reference => reference.push(line),
            Supports::Alternate(i) => {
                alleles.entry(text(&c.alternates[usize::from(i)]).to_owned()).or_default().push(line);
            }
            Supports::Other => alleles.entry("UNCALLED_ALLELE".to_owned()).or_default().push(line),
        }
    }
    reference.sort();
    writeln!(out, "{n}\t{}\tREF\t{}", c.start, reference.join(";"))?;
    for (allele, mut lines) in alleles {
        lines.sort();
        writeln!(out, "{n}\t{}\t{allele}\t{}", c.start, lines.join(";"))?;
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().collect();
    let [_, reads_path, reference_path, small_model, contig, start, end, prefix, diploid_from @ ..] = &args[..] else {
        return Err("usage: stages READS REFERENCE SMALL_MODEL CONTIG START END OUTPUT_PREFIX".into());
    };
    let small_model = SmallModel::load(Path::new(small_model))?;
    let reference = Reference::open(Path::new(reference_path))?;
    let sequence = reference.sequence(contig)?.ok_or("no such contig")?;
    let bases: Vec<u8> = sequence.as_ref().as_ref().to_ascii_uppercase();
    let mut source = IndexedReads::open(Path::new(reads_path), Some(&reference))?;
    Reads::prepare(&mut source);
    let interval = Interval { start: start.parse()?, end: end.parse()? };

    let open = |stage: &str| File::create(format!("{prefix}.{stage}.tsv")).map(BufWriter::new);
    let (mut reads_out, mut counts_out, mut gvcf_out) = (open("reads")?, open("counts")?, open("gvcf")?);
    let (mut candidates_out, mut support_out) = (open("candidates")?, open("support")?);
    let (mut phases_out, mut small_out, mut images_out) = (open("phases")?, open("small")?, open("images")?);
    let len = bases.len() as u32;
    let haploid_but = match diploid_from {
        [] => None,
        [from, ..] => Some(vec![Interval { start: from.parse()?, end: len }]),
    };
    let called = CalledContig { name: contig.clone(), len, intervals: vec![interval], haploid_but };
    let partitions: Vec<Interval> = called.partitions().collect();
    let mut all = Reads::default();
    all.load(&mut source, contig, &partitions)?;
    let mut counts = AlleleCounts::default();
    for (i, &partition) in partitions.iter().enumerate() {
        let n = i + 1;
        let reads = all.of_partition(i);
        for i in 0..reads.len() {
            let read = reads.get(i);
            writeln!(
                reads_out,
                "{n}\t{}\t{}\t{}\t{}\t{}",
                key(&reads, i),
                read.start,
                read.mapping_quality,
                u8::from(read.reverse),
                read.seq.len()
            )?;
        }
        let padded = partition.padded(called.len);
        counts.count(padded, &reads, &bases);
        let candidates = counts.candidates(&reads, &bases);
        for (position, (shown, depth)) in (padded.start..).zip(counts.depths()) {
            writeln!(counts_out, "{n}\t{position}\t{}\t{shown}\t{depth}\t0", char::from(bases[position as usize]))?;
        }
        let phasing = phasing::phase(&candidates, &reads);
        for (i, phase) in phasing.iter().flat_map(|p| p.reads.iter().enumerate()) {
            writeln!(phases_out, "{n}\t{}\t{phase}", key(&reads, i))?;
        }
        let mut features = Vec::new();
        let within = |c: &&Candidate| (partition.start..partition.end).contains(&c.start);
        for c in candidates.iter().filter(within) {
            let encoder = Encoder::new(c, phasing.as_ref().map(|p| &p.reads[..]));
            AlleleSet::all(c.alternates.len()).for_each(|set| encoder.write(set, &mut features));
        }
        let probabilities = small_model.predict(&features)?;
        let sets =
            candidates.iter().filter(within).flat_map(|c| AlleleSet::all(c.alternates.len()).map(move |s| (c, s)));
        for (((c, set), p), x) in sets.zip(&probabilities).zip(features.as_chunks::<{ small_model::FEATURES }>().0) {
            writeln!(
                small_out,
                "{n}\t{}\t{}\t{}\t{}\t{}",
                c.start,
                join(set.alleles(), ","),
                u8::from(small_model::is_sure(c, set, p)),
                join(p.iter().map(|p| format!("{:08x}", p.to_bits())), ","),
                join(x, ",")
            )?;
        }
        let mut images = Images::new(&reads, phasing.as_ref().map(|p| &p.reads[..]), &bases);
        let mut probabilities = probabilities.iter();
        for c in candidates.iter().filter(within) {
            let mut unsure: Vec<AlleleSet> = AlleleSet::all(c.alternates.len()).collect();
            unsure.retain(|&set| !probabilities.next().is_some_and(|p| small_model::is_sure(c, set, p)));
            if unsure.is_empty() {
                continue;
            }
            let mut drawn = Drawn::default();
            images.draw(c, &unsure, &mut drawn);
            let mut pixels = &drawn.pixels[..];
            for (set, &rows) in unsure.iter().zip(&drawn.rows) {
                let (image, rest) = pixels.split_at(usize::from(rows) * ROW_BYTES);
                pixels = rest;
                // DeepVariant's image has the black rows below too.
                let whole = [image, &[0; IMAGE_BYTES][image.len()..]].concat();
                let digest: String = Md5::digest(whole).iter().map(|byte| format!("{byte:02x}")).collect();
                writeln!(images_out, "{}\t{}\t{digest}", c.start, join(set.alleles(), ","))?;
            }
        }
        for (i, c) in candidates.iter().enumerate() {
            if !(partition.start..partition.end).contains(&c.start) {
                continue;
            }
            let phases = phasing.as_ref().map(|p| &p.candidates[i]);
            let near = (c.start - u32::from(c.context_before)..).zip(&c.context).map(|(p, vaf)| format!("{p}:{vaf}"));
            writeln!(
                candidates_out,
                "{n}\t{contig}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                c.start,
                c.end(),
                text(&c.reference),
                join(c.alternates.iter().map(|a| text(a)), ","),
                c.depth,
                join(&c.allele_depths, ","),
                join(c.allele_depths[1..].iter().map(|&n| repr(f64::from(n) / f64::from(c.depth))), ","),
                phases.map_or_else(|| ".".to_owned(), |p| join(&p.phases, ",")),
                phases.map_or_else(|| ".".to_owned(), |_| format!("0-{n}")),
                phases.map_or_else(|| ".".to_owned(), |p| u8::from(p.starts_block).to_string()),
                join(near, ",")
            )?;
            support(&mut support_out, n, &reads, c)?;
        }
        let mut blocks = Vec::new();
        let within = counts.depths().skip((partition.start - padded.start) as usize).take(partition.len());
        gvcf::blocks(partition.start, within, &bases, &mut blocks, |position| called.ploidy(position));
        for block in blocks {
            let confidence = block.confidence;
            writeln!(
                gvcf_out,
                "{n}\t{contig}\t{}\t{}\t{}\t<*>\t{}\t{}\t{}\t{}",
                block.interval.start,
                block.interval.end,
                char::from(bases[block.interval.start as usize]),
                if confidence.is_reference { "0,0" } else { "-1,-1" },
                confidence.quality,
                block.min_depth,
                join(confidence.likelihoods.iter().map(|&x| repr(x)), ",")
            )?;
        }
    }
    Ok(())
}

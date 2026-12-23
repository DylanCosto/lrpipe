//! Writes what each stage of calling finds as text, for comparison with what DeepVariant's own
//! stages find (`dump_stages.py`).
//!
//! usage: stages READS REFERENCE CONTIG START END OUTPUT_PREFIX

use std::collections::BTreeMap;
use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use lrpipe_reads::{IndexedReads, Reference};
use snv_deepvariant::alleles::{AlleleCounts, Candidate, Supports};
use snv_deepvariant::gvcf;
use snv_deepvariant::phasing;
use snv_deepvariant::reads::{PartitionReads, Reads};
use snv_deepvariant::regions::{CalledContig, Interval};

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
    let [_, reads_path, reference_path, contig, start, end, prefix] = &args[..] else {
        return Err("usage: stages READS REFERENCE CONTIG START END OUTPUT_PREFIX".into());
    };
    let reference = Reference::open(Path::new(reference_path))?;
    let sequence = reference.sequence(contig)?.ok_or("no such contig")?;
    let bases: Vec<u8> = sequence.as_ref().as_ref().to_ascii_uppercase();
    let mut source = IndexedReads::open(Path::new(reads_path), Some(&reference))?;
    Reads::prepare(&mut source);
    let interval = Interval { start: start.parse()?, end: end.parse()? };
    let mut all = Reads::default();
    all.load(&mut source, contig, interval)?;

    let open = |stage: &str| File::create(format!("{prefix}.{stage}.tsv")).map(BufWriter::new);
    let (mut reads_out, mut counts_out, mut gvcf_out) = (open("reads")?, open("counts")?, open("gvcf")?);
    let (mut candidates_out, mut support_out) = (open("candidates")?, open("support")?);
    let mut phases_out = open("phases")?;
    let called = CalledContig { name: contig.clone(), len: bases.len() as u32, intervals: vec![interval] };
    let mut counts = AlleleCounts::default();
    for (partition, n) in called.partitions().zip(1..) {
        let reads = all.of_partition(partition);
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
        gvcf::blocks(partition.start, within, &bases, &mut blocks);
        for block in blocks {
            let confidence = block.confidence();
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

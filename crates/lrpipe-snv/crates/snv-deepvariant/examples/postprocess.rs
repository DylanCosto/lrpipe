//! Turns DeepVariant's own network outputs, gVCF blocks and read phases into VCF and gVCF
//! records, for comparison with what its `postprocess_variants` makes of them.
//!
//! usage: postprocess REFERENCE BED FLATTENED_DIR READ_PHASES_PREFIX SHARDS OUTPUT_PREFIX [DIPLOID_BED]
//!
//! With DIPLOID_BED the genome has one copy of each contig, except in that file's regions
//! (`--haploid_contigs` and `--par_regions_bed`).
//!
//! FLATTENED_DIR has each shard's records as text (`flatten.py`): `small.NNNNN.tsv` and
//! `main.NNNNN.tsv` with the networks' outputs and `gvcf.NNNNN.tsv` with the blocks.
//! READ_PHASES_PREFIX is that of make_examples' `--output_local_read_phasing` files.

use std::collections::HashMap;
use std::error::Error;
use std::fs;
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
use std::str::FromStr;

use lrpipe_reads::Reference;
use snv_deepvariant::alleles::{AlleleSet, Candidate};
use snv_deepvariant::assemble::{Assembler, Partition, Record};
use snv_deepvariant::calls::{Answer, Call, Model};
use snv_deepvariant::gvcf::{Block, Confidence};
use snv_deepvariant::phase_sets::ReadPhases;
use snv_deepvariant::phasing::AllelePhases;
use snv_deepvariant::regions::{CalledContig, Interval, Ploidy, called_contigs};
use snv_deepvariant::vcf::{Contig, FileKind, Records};

type Result<T> = std::result::Result<T, Box<dyn Error>>;

/// A candidate, how its alleles are phased, and the answers about it.
type Site = (Candidate, Option<AllelePhases>, Vec<Answer>);

fn numbers<T: FromStr<Err: Error + 'static>>(list: &str) -> Result<Vec<T>> {
    Ok(list.split(',').map(str::parse).collect::<std::result::Result<_, _>>()?)
}

/// The regions of a BED file.
fn read_bed(path: &str) -> Result<Vec<(String, Interval)>> {
    let mut regions = Vec::new();
    for line in fs::read_to_string(path)?.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        regions.push((fields[0].to_owned(), Interval { start: fields[1].parse()?, end: fields[2].parse()? }));
    }
    Ok(regions)
}

/// The partitions of all contigs, in order, with the number of the first of each contig.
fn partitions(contigs: &[CalledContig]) -> (Vec<(usize, Interval)>, HashMap<&str, usize>) {
    let mut all = Vec::new();
    let mut first = HashMap::new();
    for (i, contig) in contigs.iter().enumerate() {
        first.insert(&contig.name[..], all.len());
        all.extend(contig.partitions().map(|partition| (i, partition)));
    }
    (all, first)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let [_, reference, bed, flattened, phases, shards, output, diploid @ ..] = &args[..] else {
        return Err("usage: postprocess REFERENCE BED FLATTENED_DIR READ_PHASES_PREFIX SHARDS OUTPUT_PREFIX".into());
    };
    let shards: usize = shards.parse()?;
    let reference = Reference::open(reference.as_ref())?;
    let fai = fs::read_to_string(format!("{}.fai", args[1]))?;
    let mut lens: Vec<(&str, u32)> = Vec::new();
    for line in fai.lines() {
        let mut fields = line.split('\t');
        lens.push((fields.next().ok_or("no name")?, fields.next().ok_or("no length")?.parse()?));
    }
    let regions = read_bed(bed)?;
    let mut contigs = called_contigs(lens.iter().copied(), &lens.iter().copied().collect(), Some(&regions))?;
    if let [bed] = diploid {
        let diploid = read_bed(bed)?;
        for contig in &mut contigs {
            let its = diploid.iter().filter(|(name, _)| *name == contig.name);
            contig.haploid_but = Some(its.map(|&(_, interval)| interval).collect());
        }
    }
    let (intervals, first) = partitions(&contigs);
    let within = |contig: &str, start: u32| {
        let at = first[contig];
        at + intervals[at..].partition_point(|&(c, i)| c == intervals[at].0 && i.end <= start)
    };

    let mut sites: Vec<HashMap<u32, Site>> = vec![HashMap::new(); intervals.len()];
    let mut blocks: Vec<Vec<Block>> = vec![Vec::new(); intervals.len()];
    let mut reads: Vec<Option<Vec<(u64, u8)>>> = vec![None; intervals.len()];
    let confidences: HashMap<[u64; 3], &Confidence> = (0..=100)
        .flat_map(|depth| (0..=depth).map(move |reference| (reference, depth)))
        .flat_map(|(reference, depth)| {
            [Ploidy::Haploid, Ploidy::Diploid].map(|ploidy| Confidence::of(reference, depth, ploidy))
        })
        .map(|confidence| (confidence.likelihoods.map(f64::to_bits), confidence))
        .collect();
    for shard in 0..shards {
        for model in [Model::Small, Model::Main] {
            let kind = if model == Model::Small { "small" } else { "main" };
            for line in fs::read_to_string(format!("{flattened}/{kind}.{shard:05}.tsv"))?.lines() {
                let fields: Vec<&str> = line.split('\t').collect();
                let start = fields[1].parse()?;
                let (candidate, _, answers) = sites[within(fields[0], start)].entry(start).or_insert_with(|| {
                    let candidate = Candidate {
                        start,
                        reference: fields[3].into(),
                        alternates: fields[4].split(',').map(Into::into).collect(),
                        depth: fields[5].parse().expect("a depth"),
                        allele_depths: numbers(fields[6]).expect("depths"),
                        support: Vec::new(),
                        context_before: 0,
                        context: Vec::new(),
                    };
                    let phases = (fields[8] != ".").then(|| AllelePhases {
                        phases: numbers(fields[8]).expect("phases"),
                        starts_block: fields[10] == "1",
                    });
                    (candidate, phases, Vec::new())
                });
                let alleles: Vec<u8> = numbers(fields[11])?;
                let set =
                    AlleleSet::all(candidate.alternates.len()).find(|set| set.alleles().eq(alleles.iter().copied()));
                let probabilities: Vec<f64> = numbers(fields[13])?;
                let probabilities = probabilities.try_into().map_err(|_| "not three probabilities")?;
                answers.push(Answer { set: set.ok_or("no such alleles")?, model, probabilities });
            }
        }
        for line in fs::read_to_string(format!("{flattened}/gvcf.{shard:05}.tsv"))?.lines() {
            let fields: Vec<&str> = line.split('\t').collect();
            let interval = Interval { start: fields[1].parse()?, end: fields[2].parse()? };
            let likelihoods: Vec<f64> = numbers(fields[8])?;
            let likelihoods: [f64; 3] = likelihoods.try_into().map_err(|_| "not three likelihoods")?;
            let confidence = confidences.get(&likelihoods.map(f64::to_bits)).ok_or("unknown likelihoods")?;
            let block = Block { interval, min_depth: fields[7].parse()?, confidence };
            blocks[within(fields[0], interval.start)].push(block);
        }
        for line in fs::read_to_string(format!("{phases}-{shard:05}-of-{shards:05}.tsv"))?.lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            let region: usize = fields[2].parse()?;
            let key = BuildHasherDefault::<DefaultHasher>::default().hash_one(fields[0]);
            let partition = reads[(region - 1) * shards + shard].get_or_insert_default();
            if fields[1] != "0" {
                partition.push((key, fields[1].parse()?));
            }
        }
    }

    let ids: HashMap<&str, i32> = lens.iter().map(|&(name, _)| name).zip(0..).collect();
    let sequences: Vec<_> = contigs.iter().map(|c| reference.sequence(&c.name)).collect::<std::io::Result<_>>()?;
    let (mut vcf, mut gvcf) = (Records::default(), Records::default());
    let mut give = |i: usize, record: Record<'_>| {
        let contig = Contig { id: ids[&contigs[i].name[..]], name: &contigs[i].name };
        match record {
            Record::Call(call) => {
                vcf.push_call(contig, call, FileKind::Vcf);
                gvcf.push_call(contig, call, FileKind::Gvcf);
            }
            Record::Block(block) => {
                let sequence = sequences[i].as_ref().expect("the contig is in the reference");
                let base = sequence.as_ref().as_ref()[block.interval.start as usize].to_ascii_uppercase();
                gvcf.push_block(contig, &block, base);
            }
        }
    };
    let mut assembler = Assembler::default();
    for (((&(contig, interval), sites), mut blocks), reads) in intervals.iter().zip(sites).zip(blocks).zip(reads) {
        let mut sites: Vec<Site> = sites.into_values().collect();
        sites.sort_by_key(|(candidate, ..)| candidate.start);
        blocks.sort_by_key(|block| block.interval.start);
        let calls = sites
            .iter_mut()
            .map(|(candidate, phases, answers)| {
                Call::new(candidate, contigs[contig].ploidy(candidate.start), phases.as_ref(), answers)
            })
            .collect();
        let reads: Option<ReadPhases> = reads.map(|reads| reads.into_iter().collect());
        assembler.push(Partition { contig, end: interval.end, calls, blocks, reads }, &mut give);
    }
    assembler.finish(&mut give);
    fs::write(format!("{output}.vcf"), vcf.text)?;
    fs::write(format!("{output}.g.vcf"), gvcf.text)?;
    Ok(())
}

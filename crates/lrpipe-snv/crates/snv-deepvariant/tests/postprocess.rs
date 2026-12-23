//! The calls of two partitions of HG002's chromosome 20, from what DeepVariant's networks said of
//! the candidates to the lines of its VCF.

use std::collections::BTreeMap;
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};

use snv_deepvariant::alleles::{AlleleSet, Candidate};
use snv_deepvariant::assemble::{Assembler, Partition, Record};
use snv_deepvariant::calls::{Answer, Call, Model};
use snv_deepvariant::phasing::AllelePhases;
use snv_deepvariant::regions::{PARTITION_SIZE, Ploidy};
use snv_deepvariant::vcf::{Contig, FileKind, Records};

/// The first base of the first partition.
const START: u32 = 37_475_000;

fn numbers<T: std::str::FromStr<Err: std::fmt::Debug>>(list: &str) -> Vec<T> {
    list.split(',').map(|number| number.parse().expect("a number")).collect()
}

/// The answer of one line, and the candidate it is about.
fn answer(fields: &[&str]) -> (Candidate, AllelePhases, Answer) {
    let &[start, reference, alternates, depth, allele_depths, phases, first, alleles, model, probabilities] = fields
    else {
        panic!("not an answer: {fields:?}")
    };
    let candidate = Candidate {
        start: start.parse().expect("a position"),
        reference: reference.into(),
        alternates: alternates.split(',').map(Into::into).collect(),
        depth: depth.parse().expect("a depth"),
        allele_depths: numbers(allele_depths),
        support: Vec::new(),
        context_before: 0,
        context: Vec::new(),
    };
    let alleles: Vec<u8> = numbers(alleles);
    let set = AlleleSet::all(candidate.alternates.len()).find(|set| set.alleles().eq(alleles.iter().copied()));
    let model = if model == "small_model" { Model::Small } else { Model::Main };
    let probabilities = numbers(probabilities).try_into().expect("three probabilities");
    let answer = Answer { set: set.expect("a set of alleles"), model, probabilities };
    (candidate, AllelePhases { phases: numbers(phases), starts_block: first == "1" }, answer)
}

#[test]
fn calls_are_deepvariants() {
    let mut reads = [Vec::new(), Vec::new()];
    let mut sites = [BTreeMap::new(), BTreeMap::new()];
    for line in include_str!("data/postprocess.tsv").lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let partition: usize = fields[0].parse().expect("a partition");
        if let [_, name, phase] = fields[..] {
            let phase: u8 = phase.parse().expect("a phase");
            let key = BuildHasherDefault::<DefaultHasher>::default().hash_one(name);
            reads[partition].extend((phase > 0).then_some((key, phase)));
        } else {
            let (candidate, phases, answer) = answer(&fields[1..]);
            let site = sites[partition].entry(candidate.start).or_insert((candidate, phases, Vec::new()));
            site.2.push(answer);
        }
    }

    let mut records = Records::default();
    let mut give = |_: usize, record: Record<'_>| {
        if let Record::Call(call) = record {
            records.push_call(Contig { id: 0, name: "chr20" }, call, FileKind::Vcf);
        }
    };
    let mut assembler = Assembler::default();
    for ((sites, reads), number) in sites.into_iter().zip(reads).zip(1..) {
        let calls = sites.into_values().map(|(candidate, phases, mut answers)| {
            Call::new(&candidate, Ploidy::Diploid, Some(&phases), &mut answers)
        });
        let partition = Partition {
            contig: 0,
            end: START + number * PARTITION_SIZE,
            calls: calls.collect(),
            blocks: Vec::new(),
            reads: Some(reads.into_iter().collect()),
        };
        assembler.push(partition, &mut give);
    }
    assembler.finish(&mut give);
    let written = String::from_utf8(records.text).expect("ASCII");
    for (written, expected) in written.lines().zip(include_str!("data/postprocess.vcf").lines()) {
        assert_eq!(written, expected);
    }
    assert_eq!(records.spans.len(), include_str!("data/postprocess.vcf").lines().count());
}

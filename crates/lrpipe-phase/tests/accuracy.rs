//! `phase --accuracy` phases a site with two alternative alleles, which joins the variants on
//! both sides of it; without the option the site is passed over, as WhatsHap does.

use std::fs;
use std::num::NonZeroUsize;
use std::path::Path;
use std::process::{Command, Output};

use pasta::bam;
use pasta::core::Position;
use pasta::sam::{
    self,
    alignment::{
        RecordBuf,
        io::Write as _,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
        },
        record_buf::{Cigar, QualityScores, Sequence},
    },
    header::record::value::{
        Map,
        map::{self, ReferenceSequence},
    },
};

const LEN: usize = 2000;
/// 0-based positions; the middle one has two alternative alleles.
const SITES: [usize; 3] = [500, 1000, 1500];

/// A sequence without repeats to speak of.
fn reference() -> Vec<u8> {
    let mut state = 1u32;
    (0..LEN)
        .map(|_| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            b"ACGT"[(state >> 24) as usize % 4]
        })
        .collect()
}

/// The `n`th base after `base`.
fn other(base: u8, n: usize) -> u8 {
    let at = b"ACGT".iter().position(|&b| b == base).expect("a base");
    b"ACGT"[(at + n) % 4]
}

/// Haplotype 0 has the first alternative allele everywhere, haplotype 1 the reference at the outer
/// sites and the second alternative allele at the middle one.
fn haplotype(number: usize) -> Vec<u8> {
    let mut bases = reference();
    for (i, p) in SITES.into_iter().enumerate() {
        match (i, number) {
            (_, 0) => bases[p] = other(bases[p], 1),
            (1, _) => bases[p] = other(bases[p], 2),
            _ => {}
        }
    }
    bases
}

fn write_inputs(dir: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let reference = reference();
    fs::write(dir.join("ref.fa"), [b">chr1\n", &reference[..], b"\n"].concat())?;
    fs::write(dir.join("ref.fa.fai"), format!("chr1\t{LEN}\t6\t{LEN}\t{}\n", LEN + 1))?;
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length={LEN}>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    for (i, p) in SITES.into_iter().enumerate() {
        let base = |n| char::from(other(reference[p], n));
        let (alternatives, genotype) =
            if i == 1 { (format!("{},{}", base(1), base(2)), "1/2") } else { (base(1).to_string(), "0/1") };
        vcf += &format!("chr1\t{}\t.\t{}\t{alternatives}\t50\tPASS\t.\tGT\t{genotype}\n", p + 1, base(0));
    }
    fs::write(dir.join("calls.vcf"), vcf)?;

    let header = sam::Header::builder()
        .set_header(Map::<map::Header>::builder().insert(map::header::tag::SORT_ORDER, "coordinate").build()?)
        .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(NonZeroUsize::new(LEN).expect("non-empty")))
        .build();
    let path = dir.join("reads.bam");
    let mut writer = bam::io::writer::Builder.build_from_path(&path)?;
    writer.write_header(&header)?;
    // No read has both outer sites
    for start in [300, 800] {
        for i in 0..8 {
            let record = RecordBuf::builder()
                .set_name(format!("r{start}-{i}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::new(start + 1).expect("non-zero"))
                .set_mapping_quality(MappingQuality::new(60).expect("not 255"))
                .set_cigar([Op::new(Kind::Match, 900)].into_iter().collect::<Cigar>())
                .set_sequence(Sequence::from(haplotype(i % 2)[start..start + 900].to_vec()))
                .set_quality_scores(QualityScores::from(vec![35; 900]))
                .build();
            writer.write_alignment_record(&header, &record)?;
        }
    }
    writer.try_finish()?;
    drop(writer);
    let bam::Index::Bai(index) = bam::fs::index(&path)? else { return Err("not a BAI".into()) };
    bam::bai::fs::write(dir.join("reads.bam.bai"), &index)?;
    Ok(())
}

fn phase(dir: &Path, options: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_lrpipe-phase"))
        .current_dir(dir)
        .args(["phase", "--ignore-read-groups"])
        .args(options)
        .args(["-o", "phased.vcf", "calls.vcf", "reads.bam"])
        .output()
        .expect("running lrpipe-phase")
}

/// The samples' columns of the phased VCF, one per record.
fn genotypes(dir: &Path, options: &[&str]) -> Vec<String> {
    let output = phase(dir, options);
    assert!(output.status.success(), "lrpipe-phase failed:\n{}", String::from_utf8_lossy(&output.stderr));
    let text = fs::read_to_string(dir.join("phased.vcf")).expect("reading the phased VCF");
    text.lines().filter(|l| !l.starts_with('#')).map(|l| l.rsplit('\t').next().expect("a column").to_owned()).collect()
}

#[test]
fn a_site_with_two_alternatives_joins_its_neighbours() -> Result<(), Box<dyn std::error::Error>> {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("accuracy");
    fs::create_dir_all(&dir)?;
    write_inputs(&dir)?;

    let default = genotypes(&dir, &["--reference", "ref.fa"]);
    assert!(default.iter().all(|g| !g.contains('|')), "each outer site is alone: {default:?}");

    let accurate = genotypes(&dir, &["--reference", "ref.fa", "--accuracy"]);
    let expected = [["1|0:501", "1|2:501", "1|0:501"], ["0|1:501", "2|1:501", "0|1:501"]];
    assert!(expected.iter().any(|e| accurate == e), "one block, alleles by haplotype: {accurate:?}");

    let output = phase(&dir, &["--no-reference", "--accuracy"]);
    assert!(!output.status.success(), "the reads are compared with the reference, so it is needed");
    Ok(())
}

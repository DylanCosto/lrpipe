//! The index haplotag builds while it writes a BAM: the bytes a read of the finished BAM gives, at
//! every thread count, with the BAM unchanged; and the same failures, reported once the BAM is
//! written.

use std::fs;
use std::path::{Path, PathBuf};

use lrpipe_phase::haplotag::{HaplotagOptions, SupplementaryStrategy, run_haplotag};
use lrpipe_reads::bam_index::{self, Rules};
use pasta::bam;
use pasta::sam::{self, alignment::io::Write as _};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../lrpipe-snv/ci/fixture").join(name)
}

fn ont(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/ont_fixture").join(name)
}

fn scratch(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    dir
}

/// Tags `reads` into `output`.
fn haplotag(
    reads: &Path,
    output: &Path,
    regions: &[&str],
    threads: usize,
    write_index: Option<Rules>,
) -> anyhow::Result<()> {
    let text = |path: &Path| path.to_str().expect("UTF-8").to_owned();
    run_haplotag(HaplotagOptions {
        variant_file: text(&ont("phased.vcf.gz")),
        alignment_file: text(reads),
        output: Some(text(output)),
        reference: None,
        no_reference: true,
        regions: (!regions.is_empty()).then(|| regions.iter().map(ToString::to_string).collect()),
        regions_bed: None,
        ignore_linked_read: false,
        linked_read_distance_cutoff: 50_000,
        ignore_read_groups: true,
        given_samples: None,
        haplotag_list: None,
        supplementary_strategy: SupplementaryStrategy::Skip,
        supplementary_distance_threshold: 100_000,
        supplementary_strand_match: true,
        ploidy: 2,
        skip_missing_contigs: false,
        untag_missing_contigs: true,
        list_only: false,
        write_index,
        output_threads: None,
        compression_level: None,
        threads,
        // The same whatever the options, as the BAM's header has it.
        command_line: "haplotag".into(),
    })
}

/// Tags the `reads` of `regions` with and without an index at several thread counts, and checks both; the index's
/// extension.
fn check(dir: &Path, reads: &Path, regions: &[&str]) -> &'static str {
    let output = dir.join("tagged.bam");
    haplotag(reads, &output, regions, 1, None).expect("tagged");
    let bam = fs::read(&output).expect("the BAM");
    let expected_index = bam::fs::index(&output).expect("indexed");
    bam_index::write_beside(&output, &expected_index).expect("written");
    let extension = if matches!(expected_index, bam::Index::Bai(_)) { "bai" } else { "csi" };
    let index_path = output.with_added_extension(extension);
    let expected = fs::read(&index_path).expect("the index");
    for threads in [1, 2, 8] {
        fs::remove_file(&index_path).expect("removed");
        haplotag(reads, &output, regions, threads, Some(Rules::BaiOrCsi)).expect("tagged and indexed");
        assert!(fs::read(&output).expect("the BAM") == bam, "the BAM, {threads} threads");
        assert!(fs::read(&index_path).expect("the index") == expected, "the index, {threads} threads");
    }
    extension
}

/// A BAM of these SAM lines, indexed.
fn write_bam(path: &Path, header: &str, lines: Vec<String>) {
    let header: sam::Header = header.parse().expect("a header");
    let mut writer = bam::io::Writer::new(fs::File::create(path).expect("created"));
    writer.write_header(&header).expect("a header");
    for line in lines {
        let record = sam::Record::try_from(line.as_bytes()).expect("a record");
        writer.write_alignment_record(&header, &record).expect("written");
    }
    writer.try_finish().expect("finished");
    drop(writer);
    let longest = header.reference_sequences().values().map(|r| r.length().get()).max();
    let rules = if longest > Some(1 << 29) { Rules::BaiOrCsi } else { Rules::Bai };
    bam_index::write_beside(path, &bam_index::index(path, rules, 1).expect("indexed")).expect("written");
}

/// Reads on two of three contigs: mapped, unmapped at their mate's position, and unplaced.
fn reads() -> Vec<String> {
    let read = |name: &str, flag: u16, contig: &str, pos: usize, len: usize, cigar: &str| {
        let bases: String = (0..len).map(|i| ['A', 'C', 'G', 'T'][(i * i / 7 + pos) % 4]).collect();
        format!("{name}\t{flag}\t{contig}\t{pos}\t0\t{cigar}\t*\t0\t0\t{bases}\t{}", "I".repeat(len))
    };
    let mut lines = Vec::new();
    for contig in ["chr1", "chr3"] {
        for i in 0..40 {
            let (pos, len) = (1 + i * 5_000, if i % 10 == 3 { 140_000 } else { 9_000 });
            lines.push(read(&format!("m{i}"), 0, contig, pos, len, &format!("{len}M")));
            lines.push(read(&format!("u{i}"), 4, contig, pos, 30_000, if i % 2 == 0 { "*" } else { "30000M" }));
        }
    }
    lines.extend((0..90).map(|i| read(&format!("n{i}"), 4, "*", 0, 5_000, "*")));
    lines
}

const CONTIGS: &str = "@SQ\tSN:chr1\tLN:900000\n@SQ\tSN:chr2\tLN:900000\n@SQ\tSN:chr3\tLN:900000\n";

#[test]
fn the_index_is_that_of_the_finished_bam() {
    let dir = scratch("write-index");
    assert_eq!(check(&dir, &fixture("ont.bam"), &[]), "bai");
    let path = dir.join("reads.bam");
    write_bam(&path, &format!("@HD\tVN:1.6\tSO:coordinate\n{CONTIGS}"), reads());
    assert_eq!(check(&dir, &path, &[]), "bai");
    // A contig without reads: the BAM is empty.
    assert_eq!(check(&dir, &path, &["chr2"]), "bai");
    fs::remove_file(dir.join("reads.bam.bai")).expect("removed");
    write_bam(&path, &format!("@HD\tVN:1.6\tSO:coordinate\n{CONTIGS}@SQ\tSN:chr4\tLN:600000000\n"), reads());
    assert_eq!(check(&dir, &path, &[]), "csi");
    fs::remove_dir_all(dir).expect("removed");
}

#[test]
fn a_bam_that_cannot_be_indexed_is_written_and_reported() {
    let dir = scratch("write-index-refused");
    let output = dir.join("tagged.bam");
    let sorted = dir.join("sorted.bam");
    write_bam(&sorted, &format!("@HD\tVN:1.6\tSO:coordinate\n{CONTIGS}"), reads());
    let unmarked = dir.join("unmarked.bam");
    write_bam(&unmarked, &format!("@HD\tVN:1.6\n{CONTIGS}"), reads());
    // WhatsHap writes regions in the order they are given.
    let backwards = ["chr1:100000-200000", "chr1:1-50000"];
    for (reads, regions) in [(&sorted, &backwards[..]), (&unmarked, &[])] {
        haplotag(reads, &output, regions, 1, None).expect("tagged");
        let bam = fs::read(&output).expect("the BAM");
        let expected = bam::fs::index(&output).map(|_| ()).expect_err("refused").to_string();
        for threads in [1, 2, 8] {
            let error = haplotag(reads, &output, regions, threads, Some(Rules::BaiOrCsi)).expect_err("refused");
            assert_eq!(format!("{error:#}"), format!("indexing {}: {expected}", output.display()));
            assert!(fs::read(&output).expect("the BAM") == bam, "the BAM, {threads} threads");
            assert!(!dir.join("tagged.bam.bai").exists() && !dir.join("tagged.bam.csi").exists());
        }
    }
    // lrpipe-snv's rules do not look at the header.
    haplotag(&unmarked, &output, &[], 2, Some(Rules::Bai)).expect("tagged and indexed");
    assert!(dir.join("tagged.bam.bai").exists());
    fs::remove_dir_all(dir).expect("removed");
}

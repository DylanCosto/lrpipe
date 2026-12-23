//! `phase --accuracy` on lrpipe-snv's ONT fixture: the output does not depend on the number of
//! threads, both copies' alleles are the genotype's, and it is close to WhatsHap's phasing.

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../lrpipe-snv/ci/fixture")
}

/// The records of the fixture's calls phased with `extra` options.
fn phase(dir: &Path, name: &str, extra: &[&str]) -> Vec<String> {
    let out = dir.join(name);
    let output = Command::new(env!("CARGO_BIN_EXE_lrpipe-phase"))
        .args(["phase", "--ignore-read-groups", "--reference"])
        .arg(fixture().join("chr20_window.fa.gz"))
        .args(extra)
        .arg("-o")
        .arg(&out)
        .arg(fixture().join("expected/merge_output.vcf"))
        .arg(fixture().join("ont.bam"))
        .output()
        .expect("running lrpipe-phase");
    assert!(output.status.success(), "lrpipe-phase failed:\n{}", String::from_utf8_lossy(&output.stderr));
    let text = fs::read_to_string(out).expect("reading the phased VCF");
    text.lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect()
}

/// Position -> (genotype, phase set) of the phased calls.
fn phases(records: &[String]) -> HashMap<&str, (&str, &str)> {
    records
        .iter()
        .filter_map(|record| {
            let columns: Vec<&str> = record.split('\t').collect();
            let set = columns[8].split(':').position(|key| key == "PS")?;
            let values: Vec<&str> = columns[9].split(':').collect();
            values[0].contains('|').then(|| (columns[1], (values[0], values[set])))
        })
        .collect()
}

#[test]
fn accuracy_phases_like_whatshap_where_reads_are_clear_whatever_the_threads() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("accuracy");
    fs::create_dir_all(&dir).expect("scratch directory");
    let one = phase(&dir, "one.vcf", &["--accuracy"]);
    let four = phase(&dir, "four.vcf", &["--accuracy", "--threads", "4"]);
    assert_eq!(one, four);

    let reads = dir.join("reads.tsv");
    let listed = phase(&dir, "listed.vcf", &["--accuracy", "--output-read-list", reads.to_str().expect("UTF-8")]);
    assert_eq!(one, listed);
    let list = fs::read_to_string(&reads).expect("reading the read list");
    assert!(list.lines().skip(1).all(|l| matches!(l.split('\t').nth(4), Some("0" | "1"))));

    let default = phase(&dir, "default.vcf", &[]);
    let (accurate, whatshap) = (phases(&one), phases(&default));
    // Within a pair of phase sets, calls agree or are all exchanged.
    let mut sets: HashMap<(&str, &str), [usize; 2]> = HashMap::new();
    for (position, (genotype, set)) in &accurate {
        if let Some((other, other_set)) = whatshap.get(position) {
            sets.entry((set, other_set)).or_default()[usize::from(genotype == other)] += 1;
        }
    }
    let shared: usize = sets.values().flatten().sum();
    let against: usize = sets.values().map(|n| n[0].min(n[1])).sum();
    assert!(shared > 400, "{shared} calls phased by both");
    assert!(against * 50 < shared, "{against} of {shared} calls on the other copy");
}

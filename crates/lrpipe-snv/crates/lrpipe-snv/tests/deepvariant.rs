//! `--caller deepvariant` from the reads to the files, against DeepVariant itself. Needs its
//! model for PacBio reads: SNV_DEEPVARIANT_MODEL, the directory `models/pacbio` of its image with
//! `smallmodels/pacbio` in its place beside it.

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

fn fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../ci/fixture")
}

/// An empty directory for the test `name`, and DeepVariant's model if there is one.
fn scratch(name: &str) -> Option<(PathBuf, PathBuf)> {
    let Some(model) = std::env::var_os("SNV_DEEPVARIANT_MODEL").map(PathBuf::from) else {
        eprintln!("skipped: no DeepVariant model (set SNV_DEEPVARIANT_MODEL)");
        return None;
    };
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("scratch directory");
    Some((dir, model))
}

/// Calls the fixture's reads as DeepVariant does, into `output`, with these options too.
fn call(model: &Path, output: &Path, options: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_lrpipe-snv"))
        .args(["run", "--caller", "deepvariant", "--platform", "hifi", "--threads", "4", "--gvcf"])
        .arg("--bam")
        .arg(fixture().join("ont.bam"))
        .arg("--ref")
        .arg(fixture().join("chr20_window.fa.gz"))
        .arg("--model-path")
        .arg(model)
        .arg("--output")
        .arg(output)
        .args(options)
        .output()
        .expect("running lrpipe-snv");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
}

/// The records of a gzipped VCF, by their fields.
fn records(path: &Path) -> Vec<Vec<String>> {
    let mut text = String::new();
    let file = fs::File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    flate2::read::MultiGzDecoder::new(file).read_to_string(&mut text).expect("gzip");
    let lines = text.lines().filter(|line| !line.starts_with('#'));
    lines.map(|line| line.split('\t').map(str::to_owned).collect()).collect()
}

/// Fails unless two records are the same but for the last digits that the networks' answers reach:
/// the quality of the call and of its genotype, and the likelihoods.
fn assert_same(found: &[String], expected: &[String]) {
    let near = |a: &str, b: &str, most: f64| match (a.parse::<f64>(), b.parse::<f64>()) {
        (Ok(a), Ok(b)) => (a - b).abs() <= most,
        _ => a == b,
    };
    let context = || format!("found    {}\nexpected {}", found.join(" "), expected.join(" "));
    assert_eq!(found.len(), expected.len(), "{}", context());
    for (i, (a, b)) in found.iter().zip(expected).enumerate() {
        match i {
            5 => assert!(near(a, b, 0.2), "QUAL\n{}", context()),
            9 => {
                let (a, b): (Vec<&str>, Vec<&str>) = (a.split(':').collect(), b.split(':').collect());
                assert_eq!(a.len(), b.len(), "{}", context());
                for ((key, a), b) in expected[8].split(':').zip(a).zip(b) {
                    let same = match key {
                        "GQ" => near(a, b, 1.0),
                        "PL" => a.split(',').zip(b.split(',')).all(|(a, b)| near(a, b, 1.0)),
                        _ => a == b,
                    };
                    assert!(same, "{key}\n{}", context());
                }
            }
            _ => assert_eq!(a, b, "{}", context()),
        }
    }
}

/// The fixture's reads are of another platform than the model's. DeepVariant calls them all the
/// same, and so should this.
#[test]
fn the_files_are_deepvariants() {
    let Some((dir, model)) = scratch("deepvariant") else { return };
    call(&model, &dir, &["--bed-fn", fixture().join("deepvariant.bed").to_str().expect("UTF-8"), "--print-ref-calls"]);
    for (name, its) in [("merge_output.vcf.gz", "deepvariant.vcf.gz"), ("merge_output.gvcf.gz", "deepvariant.gvcf.gz")]
    {
        let found = records(&dir.join(name));
        let expected = records(&fixture().join("expected").join(its));
        assert_eq!(found.len(), expected.len(), "{name}");
        found.iter().zip(&expected).for_each(|(found, expected)| assert_same(found, expected));
        assert!(dir.join(name).with_extension("gz.tbi").is_file(), "{name}.tbi");
    }
}

#[test]
fn a_run_where_there_are_no_reads_writes_blocks_and_no_calls() {
    let Some((dir, model)) = scratch("deepvariant-no-reads") else { return };
    let bed = dir.join("elsewhere.bed");
    fs::write(&bed, "chr20\t30300000\t30301000\n").expect("written");
    let output = dir.join("out");
    call(&model, &output, &["--bed-fn", bed.to_str().expect("UTF-8"), "--print-ref-calls", "--enable-phasing"]);
    for name in ["merge_output.vcf.gz", "phased_merge_output.vcf.gz"] {
        assert!(records(&output.join(name)).is_empty(), "{name} has no records");
        assert!(output.join(name).with_extension("gz.tbi").is_file(), "{name}.tbi");
    }
    let blocks = records(&output.join("merge_output.gvcf.gz"));
    assert_eq!(
        (blocks[0][1].as_str(), blocks.last().map(|block| block[7].as_str())),
        ("30300001", Some("END=30301000"))
    );
    assert!(blocks.iter().all(|block| block[4] == "<*>"), "{blocks:?}");
}

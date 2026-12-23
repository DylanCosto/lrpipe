//! Reads aligned to haplotypes, against what DeepVariant 1.10.0's compiled `FastPassAligner` made of
//! the same random sequences: each line holds a haplotype, a read, and `.` where that found no
//! alignment, `=` where it left the read as it was, or the position and CIGAR it gave it.

use std::fmt::Write as _;

use snv_deepvariant::reads::OpKind;
use snv_deepvariant::realign::{Haplotype, Placement};

/// A placement as the case files spell it.
fn text(placement: &Placement) -> String {
    match placement {
        Placement::Nowhere => ".".to_owned(),
        Placement::AsBefore => "=".to_owned(),
        Placement::At(start, ops) => ops.iter().fold(format!("{start}:"), |mut text, op| {
            let kind = match op.kind {
                OpKind::Match => 'M',
                OpKind::Insertion => 'I',
                OpKind::Deletion => 'D',
                _ => 'S',
            };
            write!(text, "{}{kind}", op.len).expect("writing to a String cannot fail");
            text
        }),
    }
}

/// Checks every line of a case file and returns how many there were.
fn check(cases: &str) -> usize {
    let mut haplotype = Haplotype::new(Vec::new());
    for (number, line) in cases.lines().enumerate() {
        let fields: Vec<&str> = line.split('\t').collect();
        let [bases, read, expected] = fields[..] else { panic!("line {}: {} columns", number + 1, fields.len()) };
        if haplotype.bases() != bases.as_bytes() {
            haplotype = Haplotype::new(bases.into());
        }
        let placed = haplotype.place(read.as_bytes());
        assert_eq!(text(&placed), expected, "line {}: haplotype {bases}, read {read}", number + 1);
    }
    cases.lines().count()
}

#[test]
fn reads_are_placed_as_deepvariant_places_them() {
    assert_eq!(check(include_str!("data/realign.tsv")), 160);
}

/// Opt-in: more cases, from the file `SNV_DV_REALIGN_CASES` names.
#[test]
fn more_reads_are_placed_as_deepvariant_places_them() {
    if let Ok(path) = std::env::var("SNV_DV_REALIGN_CASES") {
        assert!(check(&std::fs::read_to_string(path).expect("the case file")) > 0);
    }
}

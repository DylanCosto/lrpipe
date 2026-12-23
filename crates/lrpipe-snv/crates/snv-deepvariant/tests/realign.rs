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

/// Checks every line of a case file, those of one haplotype together, and returns how many there
/// were.
fn check(cases: &str) -> usize {
    let lines: Vec<[&str; 3]> = cases
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>().try_into().expect("a haplotype, a read and its place"))
        .collect();
    for of_one in lines.chunk_by(|a, b| a[0] == b[0]) {
        let reads: Vec<&[u8]> = of_one.iter().map(|line| line[1].as_bytes()).collect();
        let placed = Haplotype::new(of_one[0][0].into()).place(&reads);
        for ([bases, read, expected], placed) in of_one.iter().zip(&placed) {
            assert_eq!(text(placed), *expected, "haplotype {bases}, read {read}");
        }
        assert_eq!(placed.len(), of_one.len());
    }
    lines.len()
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

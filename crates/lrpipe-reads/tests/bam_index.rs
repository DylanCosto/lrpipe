//! `bam_index` against a single-threaded read of the finished file: the index of an existing BAM
//! at several thread counts, and the one built while writing, must be the same bytes, and BAMs
//! that cannot be indexed must fail with the same message.

use std::fs::{self, File};
use std::io::{self, Write as _};
use std::num::NonZero;
use std::path::{Path, PathBuf};

use lrpipe_reads::bam_index::{self, Rules, WriteIndexer};
use pasta::bam;
use pasta::bgzf;
use pasta::core::Position;
use pasta::csi::binning_index::index::reference_sequence::bin::Chunk;
use pasta::sam::alignment::io::Write as _;
use pasta::sam::alignment::record::cigar::{Op, op::Kind};
use pasta::sam::alignment::record::data::field::Tag;
use pasta::sam::alignment::record::{Flags, MappingQuality};
use pasta::sam::alignment::record_buf::{Cigar, QualityScores, RecordBuf, Sequence, data::field::Value};
use pasta::sam::{self, alignment::Record as _};

const THREADS: [usize; 5] = [1, 2, 3, 4, 8];

/// The most bytes pasta's BGZF writer puts in a block.
const BLOCK: usize = 65_495;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("lrpipe-reads-bam-index-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("temp dir");
    dir
}

/// A header with contigs of these lengths.
fn header(sort_order: &str, contigs: &[usize]) -> sam::Header {
    let mut text = format!("@HD\tVN:1.6{sort_order}\n");
    for (i, len) in contigs.iter().enumerate() {
        text.push_str(&format!("@SQ\tSN:c{i}\tLN:{len}\n"));
    }
    text.parse().expect("a header")
}

const SORTED: &str = "\tSO:coordinate";

/// `n` bases and qualities that do not compress to nothing.
fn bases(n: usize) -> (Sequence, QualityScores) {
    let noise = |i: usize| (i.wrapping_mul(2_654_435_761) >> 13) ^ (i >> 3);
    let sequence: Vec<u8> = (0..n).map(|i| b"ACGT"[noise(i) % 4]).collect();
    (Sequence::from(sequence), QualityScores::from((0..n).map(|i| (noise(i + 7) % 40) as u8).collect::<Vec<_>>()))
}

/// A read at `start` (1-based) of a contig, matching `len` bases.
fn mapped(id: usize, start: usize, len: usize) -> RecordBuf {
    let (sequence, qualities) = bases(len);
    RecordBuf::builder()
        .set_name(format!("m{id}-{start}"))
        .set_flags(Flags::empty())
        .set_reference_sequence_id(id)
        .set_alignment_start(Position::new(start).expect("1-based"))
        .set_mapping_quality(MappingQuality::new(60).expect("not 255"))
        .set_cigar([Op::new(Kind::Match, len)].into_iter().collect::<Cigar>())
        .set_sequence(sequence)
        .set_quality_scores(qualities)
        .build()
}

/// An unmapped read: at its mate's position, with a CIGAR nonetheless, or without a position.
fn unmapped(place: Option<(usize, usize)>, cigar: Option<usize>) -> RecordBuf {
    let len = cigar.unwrap_or(150);
    let (sequence, qualities) = bases(len);
    let mut record = RecordBuf::builder()
        .set_name("u")
        .set_flags(Flags::UNMAPPED)
        .set_sequence(sequence)
        .set_quality_scores(qualities)
        .build();
    if let Some((id, start)) = place {
        *record.reference_sequence_id_mut() = Some(id);
        *record.alignment_start_mut() = Position::new(start);
    }
    if cigar.is_some() {
        *record.cigar_mut() = [Op::new(Kind::Match, len)].into_iter().collect();
    }
    record
}

/// A BAM's uncompressed bytes: the header's, and each record's.
struct Encoded {
    header: Vec<u8>,
    records: Vec<Vec<u8>>,
}

fn encode(header: &sam::Header, records: &[RecordBuf]) -> Encoded {
    let mut writer = bam::io::Writer::from(Vec::new());
    writer.write_header(header).expect("a header");
    let header_bytes = writer.get_ref().clone();
    let records = records
        .iter()
        .map(|record| {
            writer.get_mut().clear();
            writer.write_alignment_record(header, record).expect("a record");
            writer.get_ref().clone()
        })
        .collect();
    Encoded { header: header_bytes, records }
}

/// What lrpipe-snv's haplotagging indexed its BAM with: no check of the header, always a BAI.
fn index_one_by_one(path: &Path) -> io::Result<bam::Index> {
    let invalid = |e: Box<dyn std::error::Error + Send + Sync>| io::Error::new(io::ErrorKind::InvalidData, e);
    let mut reader = bam::io::Reader::new(File::open(path)?);
    let header = reader.read_header()?;
    let mut indexer = bam::index::Indexer::builder().build().map_err(|e| invalid(e.into()))?;
    let mut record = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    while reader.read_record(&mut record)? != 0 {
        let end = reader.get_ref().virtual_position();
        let context = match (
            record.reference_sequence_id().transpose()?,
            record.alignment_start().transpose()?,
            record.alignment_end().transpose()?,
        ) {
            (Some(id), Some(first), Some(last)) => Some((id, first, last, !record.flags().is_unmapped())),
            _ => None,
        };
        indexer.add_record(context, Chunk::new(start, end)).map_err(|e| invalid(e.into()))?;
        start = end;
    }
    Ok(indexer.build(header.reference_sequences().len()))
}

/// An index's file, `bai` or `csi`, or why there is none.
type Outcome = Result<(&'static str, Vec<u8>), String>;

fn outcome(path: &Path, index: io::Result<bam::Index>) -> Outcome {
    let index = index.map_err(|e| e.to_string())?;
    bam_index::write_beside(path, &index).expect("written");
    let extension = match index {
        bam::Index::Bai(_) => "bai",
        bam::Index::Csi(_) => "csi",
    };
    let index_path = path.with_added_extension(extension);
    let bytes = fs::read(&index_path).expect("the index");
    fs::remove_file(index_path).expect("removed");
    Ok((extension, bytes))
}

/// The index of the BAM at `path`, which must be the one-by-one index at every thread count.
fn index_checked(path: &Path, rules: Rules) -> Outcome {
    let expected = match rules {
        Rules::BaiOrCsi => bam::fs::index(path),
        Rules::Bai => index_one_by_one(path),
    };
    let expected = outcome(path, expected);
    for threads in THREADS {
        assert_eq!(outcome(path, bam_index::index(path, rules, threads)), expected, "{rules:?}, {threads} threads");
    }
    expected
}

/// Writes the BAM through the BGZF writer of `workers` threads (0: on this one), indexing it.
fn write_indexed(path: &Path, bam: &Encoded, rules: Rules, workers: usize) -> io::Result<bam::Index> {
    let (mut indexer, out) = WriteIndexer::new(File::create(path).expect("created"), &bam.header, rules);
    let mut write = |out: &mut dyn io::Write| {
        out.write_all(&bam.header).expect("written");
        for record in &bam.records {
            out.write_all(record).expect("written");
            indexer.add(record);
        }
    };
    if let Some(workers) = NonZero::new(workers) {
        let mut out = bgzf::io::MultithreadedWriter::with_worker_count(workers, out);
        write(&mut out);
        out.finish().expect("finished");
    } else {
        let mut out = bgzf::io::Writer::new(out);
        write(&mut out);
        out.finish().expect("finished");
    }
    indexer.finish()
}

/// Checks a BAM of these records under both rules; the two outcomes.
fn check(name: &str, header: &sam::Header, records: &[RecordBuf]) -> [Outcome; 2] {
    check_encoded(name, &encode(header, records))
}

fn check_encoded(name: &str, bam: &Encoded) -> [Outcome; 2] {
    let dir = temp_dir(name);
    let path = dir.join("reads.bam");
    let mut writer = bgzf::io::Writer::new(File::create(&path).expect("created"));
    writer.write_all(&bam.header).expect("written");
    for record in &bam.records {
        writer.write_all(record).expect("written");
    }
    writer.finish().expect("finished");
    let written = fs::read(&path).expect("the BAM");

    let outcomes = [Rules::BaiOrCsi, Rules::Bai].map(|rules| {
        let expected = index_checked(&path, rules);
        for workers in [0, 1, 2, 8] {
            let while_written = dir.join("indexed.bam");
            let index = write_indexed(&while_written, bam, rules, workers);
            assert_eq!(outcome(&while_written, index), expected, "{name}: {rules:?}, {workers} workers");
            assert!(fs::read(&while_written).expect("the BAM") == written, "{name}: the BAM, {workers} workers");
        }
        expected
    });
    fs::remove_dir_all(dir).expect("removed");
    outcomes
}

/// Reads of all kinds on three of five contigs, over many blocks.
fn varied() -> Vec<RecordBuf> {
    let mut records = Vec::new();
    for id in [0, 1, 3] {
        for i in 0..60 {
            let start = 1 + i * 9_000;
            // Some over several blocks.
            records.push(mapped(id, start, if i % 20 == 7 { 150_000 } else { 1_000 + 137 * i }));
            if i % 5 == 0 {
                records.push(unmapped(Some((id, start)), None));
                records.push(unmapped(Some((id, start)), Some(40_000)));
            }
            if i % 9 == 0 {
                // No reference bases, and no CIGAR at all.
                let mut record = mapped(id, start, 90);
                *record.cigar_mut() = [Op::new(Kind::SoftClip, 90)].into_iter().collect();
                records.push(record.clone());
                *record.cigar_mut() = Cigar::default();
                records.push(record);
            }
        }
    }
    records.extend((0..700).map(|_| unmapped(None, None)));
    records
}

#[test]
fn reads_of_all_kinds() {
    let header = header(SORTED, &[1_000_000; 5]);
    let [first, second] = check("varied", &header, &varied()).map(|o| o.expect("indexed"));
    assert_eq!((first.0, second.0), ("bai", "bai"));
    assert_ne!(first.1, second.1, "the rules differ on unmapped reads with a CIGAR");
}

#[test]
fn no_reads() {
    for contigs in [&[][..], &[1_000, 2_000]] {
        let outcomes = check("empty", &header(SORTED, contigs), &[]);
        assert!(outcomes.iter().all(Result::is_ok), "{outcomes:?}");
    }
}

#[test]
fn only_unplaced_reads() {
    let records: Vec<_> = (0..2_000).map(|_| unmapped(None, None)).collect();
    let outcomes = check("unplaced", &header(SORTED, &[1_000]), &records);
    assert!(outcomes.iter().all(Result::is_ok), "{outcomes:?}");
}

#[test]
fn records_ending_where_a_block_does() {
    let header = header(SORTED, &[1_000_000]);
    // A record of these many bytes, block size included: one of no bases, with a text filling it.
    let sized = |start: usize, size: usize| {
        let mut record = mapped(0, start, 0);
        *record.cigar_mut() = [Op::new(Kind::Deletion, 10)].into_iter().collect();
        let empty = encode(&header, std::slice::from_ref(&record)).records[0].len();
        let text = "x".repeat(size - empty - 4);
        record.data_mut().insert(Tag::new(b'X', b'T'), Value::String(text.into()));
        assert_eq!(encode(&header, std::slice::from_ref(&record)).records[0].len(), size);
        record
    };
    let first = BLOCK - encode(&header, &[]).header.len();
    // The records end at the end of a block, one byte before and after it, and the last at the
    // end of the last block or not.
    for (i, sizes) in
        [vec![first], vec![first, BLOCK], vec![first - 1, BLOCK, 2 * BLOCK + 1, 200], vec![first + 1, 200]]
            .iter()
            .enumerate()
    {
        let records: Vec<_> = sizes.iter().enumerate().map(|(j, &size)| sized(1 + 20_000 * j, size)).collect();
        let outcomes = check(&format!("block-ends-{i}"), &header, &records);
        assert!(outcomes.iter().all(Result::is_ok), "{outcomes:?}");
    }
}

#[test]
fn a_header_over_several_blocks() {
    let outcomes = check("header", &header(SORTED, &[5_000; 20_000]), &[mapped(19_998, 7, 300)]);
    assert!(outcomes.iter().all(Result::is_ok), "{outcomes:?}");
}

#[test]
fn a_cigar_of_more_operations_than_fit_the_record() {
    let mut record = mapped(0, 100, 70_000);
    *record.cigar_mut() =
        (0..70_000).map(|i| Op::new(if i % 2 == 0 { Kind::Match } else { Kind::SequenceMismatch }, 1)).collect();
    let records = [record, mapped(0, 69_000, 500)];
    let outcomes = check("long-cigar", &header(SORTED, &[1_000_000]), &records);
    assert!(outcomes.iter().all(Result::is_ok), "{outcomes:?}");
}

#[test]
fn a_contig_too_long_for_a_bai() {
    let header = header(SORTED, &[1_000, 600_000_000]);
    let near = [mapped(0, 5, 100), mapped(1, 900, 100_000)];
    let [first, second] = check("long-contig", &header, &near).map(|o| o.expect("indexed").0);
    assert_eq!((first, second), ("csi", "bai"));
    let far = [mapped(1, 900, 100_000), mapped(1, 550_000_000, 100)];
    let [first, second] = check("long-contig-far", &header, &far);
    assert_eq!(first.expect("a CSI covers it").0, "csi");
    assert!(second.expect_err("past what a BAI covers").contains("max position"));
}

#[test]
fn reads_out_of_order() {
    let contigs = [1_000_000; 3];
    let position = [mapped(0, 5_000, 100_000), mapped(0, 4_000, 100), mapped(1, 1, 100)];
    let contig = [mapped(1, 5_000, 100), mapped(0, 4_000, 100_000), mapped(1, 6_000, 100)];
    for (name, records) in [("position", position), ("contig", contig)] {
        let outcomes = check(&format!("unsorted-{name}"), &header(SORTED, &contigs), &records);
        assert!(outcomes.iter().all(Result::is_err), "{name}: {outcomes:?}");
    }
    // Sorted, but the header does not say so.
    for order in ["", "\tSO:unsorted"] {
        let [first, second] = check("unmarked", &header(order, &contigs), &[mapped(0, 1, 100)]);
        assert!(first.expect_err("refused").starts_with("invalid sort order"));
        second.expect("indexed all the same");
    }
}

#[test]
fn a_record_with_an_invalid_field() {
    let mut bam = encode(&header(SORTED, &[1_000_000]), &[mapped(0, 1, 100_000), mapped(0, 2, 100), mapped(0, 3, 9)]);
    // The position, after the block size and the reference sequence.
    bam.records[1][8..12].copy_from_slice(&(-5_i32).to_le_bytes());
    let outcomes = check_encoded("invalid", &bam);
    assert!(outcomes.iter().all(Result::is_err), "{outcomes:?}");
}

#[test]
fn blocks_of_other_writers() {
    // Blocks as long as they come, and empty ones between and before the end.
    let dir = temp_dir("blocks");
    let path = dir.join("reads.bam");
    let bam = encode(&header(SORTED, &[1_000_000; 5]), &varied());
    let empty_block = bgzf::io::Writer::new(Vec::new()).finish().expect("the end-of-file block");
    let mut file = Vec::new();
    for (i, part) in std::iter::once(&bam.header).chain(&bam.records).enumerate() {
        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer.write_all(part).expect("written");
        writer.flush().expect("written");
        file.extend(writer.into_inner());
        if i % 7 == 0 {
            file.extend_from_slice(&empty_block);
        }
    }
    file.extend_from_slice(&empty_block);
    fs::write(&path, &file).expect("written");
    for rules in [Rules::BaiOrCsi, Rules::Bai] {
        index_checked(&path, rules).expect("indexed");
    }

    // Cut short, within a block or between two, and damaged.
    fs::write(&path, &file[..file.len() / 2]).expect("written");
    for rules in [Rules::BaiOrCsi, Rules::Bai] {
        index_checked(&path, rules).expect_err("cut short");
    }
    let middle = file.len() / 2;
    file[middle..middle + 40].fill(0x55);
    fs::write(&path, &file).expect("written");
    for rules in [Rules::BaiOrCsi, Rules::Bai] {
        for threads in THREADS {
            bam_index::index(&path, rules, threads).expect_err("damaged");
        }
    }
    fs::remove_dir_all(dir).expect("removed");
}

#[test]
fn a_bam_not_written_whole_has_no_index() {
    let bam = encode(&header(SORTED, &[1_000_000]), &[mapped(0, 1, 100_000), mapped(0, 2, 100)]);
    let (mut indexer, out) = WriteIndexer::new(Vec::new(), &bam.header, Rules::BaiOrCsi);
    let mut out = bgzf::io::Writer::new(out);
    out.write_all(&bam.header).expect("written");
    for record in &bam.records {
        out.write_all(record).expect("written");
        indexer.add(record);
    }
    // The last block is still in the writer.
    drop(out.into_inner());
    indexer.finish().expect_err("the last block is missing");
}

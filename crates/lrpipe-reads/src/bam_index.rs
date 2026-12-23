//! Indexes of coordinate-sorted BAM files: built from a file on several threads ([`index`]), or
//! while the file is written, without reading it again ([`WriteIndexer`]).
//!
//! Both give the index a single-threaded read of the finished file gives, byte for byte: what a
//! record adds to the index is decided in one place ([`Rules`]), and only where the positions of
//! the records come from differs.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, Write};
use std::num::NonZero;
use std::path::Path;
use std::sync::mpsc::{Receiver, Sender, channel};

use pasta::bam::{self, RecordRef, bai, index::Indexer};
use pasta::bgzf::{self, VirtualPosition};
use pasta::core::Position;
use pasta::csi;
use pasta::csi::binning_index::index::reference_sequence::bin::Chunk;
use pasta::sam::alignment::record::Cigar as _;
use pasta::sam::header::record::value::map::header::{sort_order::COORDINATE, tag::SORT_ORDER};

/// Which index a BAM gets, and which BAMs are refused. In both, records out of order fail.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rules {
    /// As [`pasta::bam::fs::index`]: a BAI, or a CSI when a contig is too long for a BAI. The
    /// header must say the file is sorted by coordinate. An unmapped read placed at its mate's
    /// position ends where it starts.
    BaiOrCsi,
    /// Always a BAI, so a record past the 2^29 bases it covers fails. The header need not say how
    /// the file is sorted. An unmapped read ends where its CIGAR, if it has one, says.
    Bai,
}

/// Where a record is aligned: its reference sequence, start and end, and whether it is mapped.
/// None for a record the index only counts.
type Context = Option<(usize, Position, Position, bool)>;

impl Rules {
    /// The indexer for files with this header.
    fn indexer(self, header: &pasta::sam::Header) -> io::Result<Indexer> {
        let mut builder = Indexer::builder();
        if self == Self::BaiOrCsi {
            let order = header.header().and_then(|h| h.other_fields().get(&SORT_ORDER));
            if order.is_none_or(|order| order != COORDINATE) {
                return Err(invalid_data(format!("invalid sort order: expected Some(\"coordinate\"), got {order:?}")));
            }
            let longest = header.reference_sequences().values().map(|r| r.length().get()).max();
            builder = builder.set_max_position_hint(longest.and_then(Position::new).unwrap_or(Position::MIN));
        }
        builder.build().map_err(invalid_data)
    }

    /// What the index needs of a record (its bytes without the block size).
    fn context(self, record: &[u8]) -> io::Result<Context> {
        let record = RecordRef::new(record).ok_or_else(|| invalid_data("a record without its fixed fields"))?;
        let id = record.reference_sequence_id().transpose()?;
        let start = record.alignment_start().transpose()?;
        let is_unmapped = record.flags().is_unmapped();
        let Some(start) = start else { return Ok(None) };
        let end = match self {
            Self::BaiOrCsi if id.is_none() || is_unmapped => start,
            // A read of no reference bases ends where it starts.
            _ => match record.cigar().alignment_span()? {
                0 => start,
                span => start.checked_add(span - 1).ok_or_else(|| invalid_data("a record's end overflows"))?,
            },
        };
        Ok(id.map(|id| (id, start, end, !is_unmapped)))
    }
}

fn invalid_data(e: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e)
}

/// Indexes the BAM at `path` on at most `threads` threads.
///
/// # Errors
///
/// If the BAM cannot be read, or `rules` refuse it (see [`Rules`]).
pub fn index(path: &Path, rules: Rules, threads: usize) -> io::Result<bam::Index> {
    let file = File::open(path)?;
    // Besides its workers, the reader has a thread reading the file, and this one parses.
    match NonZero::new(threads.saturating_sub(2)) {
        Some(workers) => index_records(bgzf::io::MultithreadedReader::try_with_worker_count(workers, file)?, rules),
        None => index_records(bgzf::io::Reader::new(file), rules),
    }
}

fn index_records<R: bgzf::io::Read>(reader: R, rules: Rules) -> io::Result<bam::Index> {
    let mut reader = bam::io::Reader::from(reader);
    let header = reader.read_header()?;
    let mut indexer = rules.indexer(&header)?;
    let mut record = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    while reader.read_record(&mut record)? != 0 {
        let end = reader.get_ref().virtual_position();
        indexer.add_record(rules.context(record.as_ref())?, Chunk::new(start, end)).map_err(invalid_data)?;
        start = end;
    }
    Ok(indexer.build(header.reference_sequences().len()))
}

/// Writes `index` beside the BAM at `path`, as `path.bai` or `path.csi`.
///
/// # Errors
///
/// If it cannot be written.
pub fn write_beside(path: &Path, index: &bam::Index) -> io::Result<()> {
    match index {
        bam::Index::Bai(index) => bai::fs::write(path.with_added_extension("bai"), index),
        bam::Index::Csi(index) => csi::fs::write(path.with_added_extension("csi"), index),
    }
}

/// Indexes a BAM while it is written.
///
/// Where a record lands is known only once the BGZF block it ends in is compressed, on another
/// thread and later. So the BGZF writer writes through a [`BlockSizes`], which tells the indexer
/// the size of each block that passes, and records wait here until their block has: no more of
/// them than the BGZF writer holds blocks of.
#[derive(Debug)]
pub struct WriteIndexer {
    rules: Rules,
    /// The indexer, or why the file cannot be indexed. That does not stop the BAM being written,
    /// and is reported at the end, as when a finished file is indexed.
    indexer: io::Result<OpenIndexer>,
    sizes: Receiver<BlockSize>,
    waiting: VecDeque<Waiting>,
    /// Uncompressed bytes written so far.
    written: u64,
    /// The uncompressed and the compressed offset of the first block that has not passed yet.
    next_block: (u64, u64),
}

/// [`Indexer`] with what else building the index takes.
struct OpenIndexer {
    indexer: Indexer,
    reference_sequence_count: usize,
    /// Where the last record added ends, and the next starts.
    end: VirtualPosition,
}

impl std::fmt::Debug for OpenIndexer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OpenIndexer").field("end", &self.end).finish_non_exhaustive()
    }
}

/// The header or a record whose last block has not passed yet.
#[derive(Debug)]
struct Waiting {
    /// The uncompressed offset it ends at.
    end: u64,
    /// None for the header.
    record: Option<io::Result<Context>>,
}

impl WriteIndexer {
    /// An indexer for the BAM whose header is encoded in `header`, with the writer to give the
    /// BGZF writer in place of `out`. The header must be written first.
    pub fn new<W: Write>(out: W, header: &[u8], rules: Rules) -> (Self, BlockSizes<W>) {
        let indexer = bam::io::Reader::from(header).read_header().and_then(|header| {
            Ok(OpenIndexer {
                indexer: rules.indexer(&header)?,
                reference_sequence_count: header.reference_sequences().len(),
                end: VirtualPosition::MIN,
            })
        });
        let (send, sizes) = channel();
        let written = header.len() as u64;
        let indexer = WriteIndexer {
            rules,
            indexer,
            sizes,
            waiting: VecDeque::from([Waiting { end: written, record: None }]),
            written,
            next_block: (0, 0),
        };
        (indexer, BlockSizes { inner: out, sizes: send, frame: Frame::default() })
    }

    /// Notes a record that has been written: its bytes, block size included.
    ///
    /// # Panics
    ///
    /// If its read name, CIGAR, sequence and qualities do not fit in it.
    pub fn add(&mut self, record: &[u8]) {
        self.written += record.len() as u64;
        if self.indexer.is_ok() {
            let context = self.rules.context(record.get(size_of::<u32>()..).unwrap_or_default());
            self.waiting.push_back(Waiting { end: self.written, record: Some(context) });
        }
        self.settle();
    }

    /// Indexes the records whose blocks have passed.
    fn settle(&mut self) {
        while let Ok(block) = self.sizes.try_recv() {
            let (start, offset) = self.next_block;
            let (end, next_offset) = (start + u64::from(block.uncompressed), offset + u64::from(block.compressed));
            self.next_block = (end, next_offset);
            while self.waiting.front().is_some_and(|w| w.end <= end)
                && let Some(waiting) = self.waiting.pop_front()
            {
                // As a reader has it, the end of a block is the start of the next.
                let position = if waiting.end == end {
                    (next_offset, 0)
                } else {
                    // Less than the block's length, which its size fields limit to 2^16.
                    (offset, (waiting.end - start) as u16)
                };
                if let Ok(open) = &mut self.indexer
                    && let Err(e) = open.settle(waiting.record, position)
                {
                    self.indexer = Err(e);
                }
            }
        }
    }

    /// The index, once the BGZF writer has written its last block.
    ///
    /// # Errors
    ///
    /// If the [`Rules`] refuse the file, or part of it has not been written.
    pub fn finish(mut self) -> io::Result<bam::Index> {
        self.settle();
        let open = self.indexer?;
        if !self.waiting.is_empty() || self.next_block.0 != self.written {
            return Err(io::Error::other("the BAM was not written whole"));
        }
        Ok(open.indexer.build(open.reference_sequence_count))
    }
}

impl OpenIndexer {
    /// Adds a record (None: passes the header) that ends at `position`.
    fn settle(&mut self, record: Option<io::Result<Context>>, position: (u64, u16)) -> io::Result<()> {
        let end = VirtualPosition::try_from(position).map_err(invalid_data)?;
        if let Some(context) = record {
            self.indexer.add_record(context?, Chunk::new(self.end, end)).map_err(invalid_data)?;
        }
        self.end = end;
        Ok(())
    }
}

/// Sizes of a BGZF block.
#[derive(Clone, Copy, Debug)]
struct BlockSize {
    compressed: u32,
    uncompressed: u32,
}

/// Passes what a BGZF writer writes on unchanged, telling a [`WriteIndexer`] the size of each
/// block.
#[derive(Debug)]
pub struct BlockSizes<W> {
    inner: W,
    sizes: Sender<BlockSize>,
    frame: Frame,
}

impl<W: Write> Write for BlockSizes<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(buf)?;
        let mut rest = &buf[..n];
        while !rest.is_empty() {
            let (taken, block) = self.frame.take(rest)?;
            rest = &rest[taken..];
            if let Some(block) = block {
                // Without its indexer, the file is still written.
                let _ = self.sizes.send(block);
            }
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// Bytes of a BGZF block's header, whose last two are the block's size less one (`BSIZE`).
const FRAME_HEADER_SIZE: usize = 18;

/// The block being written, as far as it has passed.
#[derive(Debug, Default)]
struct Frame {
    header: [u8; FRAME_HEADER_SIZE],
    /// The last four bytes that passed; at the block's end, its uncompressed size (`ISIZE`).
    last: [u8; 4],
    /// Bytes that passed.
    len: usize,
}

impl Frame {
    /// Takes the bytes of `src` up to the end of the header or of the block; how many it took, and
    /// the block's sizes if they were its last.
    fn take(&mut self, src: &[u8]) -> io::Result<(usize, Option<BlockSize>)> {
        if self.len < FRAME_HEADER_SIZE {
            let n = src.len().min(FRAME_HEADER_SIZE - self.len);
            self.header[self.len..self.len + n].copy_from_slice(&src[..n]);
            self.len += n;
            return Ok((n, None));
        }
        let size = usize::from(u16::from_le_bytes([self.header[16], self.header[17]])) + 1;
        // A gzip member with the one extra field BGZF has.
        if !self.header.starts_with(&[0x1f, 0x8b]) || self.header[12..14] != *b"BC" || size <= FRAME_HEADER_SIZE + 4 {
            return Err(invalid_data("not a BGZF block"));
        }
        let n = src.len().min(size - self.len);
        let tail = &src[n.saturating_sub(4)..n];
        self.last.copy_within(tail.len().., 0);
        self.last[4 - tail.len()..].copy_from_slice(tail);
        self.len += n;
        if self.len < size {
            return Ok((n, None));
        }
        self.len = 0;
        // At most 2^16 as BSIZE is a u16.
        Ok((n, Some(BlockSize { compressed: size as u32, uncompressed: u32::from_le_bytes(self.last) })))
    }
}

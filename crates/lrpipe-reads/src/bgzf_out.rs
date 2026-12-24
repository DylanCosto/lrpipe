//! The BGZF level of the files lrpipe's tools write.

use std::io::Write;

use pasta::bgzf::io::Writer;
use pasta::bgzf::io::writer::{Builder, CompressionLevel};

/// The level of the tools' BGZF output that has no level option of its own: VCF, BED and
/// bedMethyl, and the BAMs `lrpipe run` merges.
///
/// Set here and not left to pasta, whose default is 1 since 0.11.0, a level tuned for BAM of long
/// reads: VCF and BED are 8-12% larger at 1 than at 5.
pub const LEVEL: CompressionLevel = match CompressionLevel::new(5) {
    Some(level) => level,
    None => panic!("5 is a valid level"),
};

/// A BGZF writer at [`LEVEL`].
pub fn writer<W: Write>(inner: W) -> Writer<W> {
    Builder::default().set_compression_level(LEVEL).build_from_writer(inner)
}

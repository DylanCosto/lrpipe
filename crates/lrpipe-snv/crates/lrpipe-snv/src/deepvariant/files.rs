//! The VCF and the gVCF, written as the calls come.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow};
use pasta::variant::Header;
use pasta::variant::io::writer::{IndexRequest, OutputType, WriteOptions, Writer};
use snv_deepvariant::assemble::Record;
use snv_deepvariant::calls::Filter;
use snv_deepvariant::vcf::{Contig, FileKind, Records};

use crate::settings::RunArgs;

/// A VCF or gVCF that is being written, in a directory of its own until it is complete.
struct File {
    kind: FileKind,
    writer: Writer,
    records: Records,
    path: PathBuf,
    /// Where it belongs.
    destination: PathBuf,
}

/// The index beside a file.
fn index(path: &Path) -> PathBuf {
    path.with_added_extension("tbi")
}

impl File {
    fn create(path: PathBuf, destination: PathBuf, header: &Header, kind: FileKind, threads: usize) -> Result<Self> {
        let options = WriteOptions { output_type: OutputType::VcfBgzf, level: None, threads };
        let context = || format!("writing {}", path.display());
        let mut writer = Writer::create(Some(&path), &options).with_context(context)?;
        writer.request_index(IndexRequest { path: index(&path), min_shift: 0 })?;
        writer.write_header(header).with_context(context)?;
        Ok(Self { kind, writer, records: Records::default(), path, destination })
    }

    /// Writes the records there are.
    fn write(&mut self, header: &Header) -> Result<()> {
        self.writer
            .write_spans(header, &self.records.text, &self.records.spans)
            .with_context(|| format!("writing {}", self.path.display()))?;
        self.records.clear();
        Ok(())
    }

    fn finish(self) -> Result<()> {
        self.writer.finish().with_context(|| format!("writing {}", self.path.display()))?;
        for (from, to) in [(&self.path, &self.destination), (&index(&self.path), &index(&self.destination))] {
            fs::rename(from, to).with_context(|| format!("moving {} to {}", from.display(), to.display()))?;
        }
        Ok(())
    }
}

/// The files a run writes.
pub(super) struct Files {
    header: Header,
    vcf: File,
    gvcf: Option<File>,
    /// Whether the VCF has the candidates that turned out not to be variants too.
    all_calls: bool,
    /// The calls with a variant so far.
    pub(super) variants: u64,
}

impl Files {
    /// Creates the files `args` ask for in the directory `tmp`, to be moved to `--output` once they
    /// are complete.
    pub(super) fn create(args: &RunArgs, tmp: &Path, header: &str, threads: usize) -> Result<Self> {
        let header = Header::parse(header.as_bytes()).map_err(|e| anyhow!("the VCF header: {e}"))?;
        // Compression is a small part of the work, but on one thread it would hold up the rest.
        let threads = threads.div_ceil(4);
        let file = |name: &str, kind| File::create(tmp.join(name), args.output.join(name), &header, kind, threads);
        let vcf = file("merge_output.vcf.gz", FileKind::Vcf)?;
        let gvcf = args.gvcf.on().then(|| file("merge_output.gvcf.gz", FileKind::Gvcf)).transpose()?;
        Ok(Self { vcf, gvcf, all_calls: args.print_ref_calls, header, variants: 0 })
    }

    /// Whether there is a gVCF, which has the blocks without variants.
    pub(super) fn has_blocks(&self) -> bool {
        self.gvcf.is_some()
    }

    /// Adds a record of `contig`, which has these `bases`.
    pub(super) fn push(&mut self, contig: Contig<'_>, bases: &[u8], record: Record<'_>) {
        match record {
            Record::Call(call) => {
                let is_variant = call.filter == Filter::Pass;
                self.variants += u64::from(is_variant);
                if self.all_calls || is_variant {
                    self.vcf.records.push_call(contig, call, self.vcf.kind);
                }
                if let Some(gvcf) = &mut self.gvcf {
                    gvcf.records.push_call(contig, call, gvcf.kind);
                }
            }
            Record::Block(block) => {
                if let Some(gvcf) = &mut self.gvcf {
                    gvcf.records.push_block(contig, &block, bases[block.interval.start as usize]);
                }
            }
        }
    }

    /// Writes the records there are.
    pub(super) fn write(&mut self) -> Result<()> {
        self.vcf.write(&self.header)?;
        self.gvcf.as_mut().map_or(Ok(()), |gvcf| gvcf.write(&self.header))
    }

    /// Completes the files, and moves them to where they belong.
    pub(super) fn finish(mut self) -> Result<()> {
        self.write()?;
        self.vcf.finish()?;
        self.gvcf.map_or(Ok(()), File::finish)
    }
}

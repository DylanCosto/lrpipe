//! The VCF and the gVCF, written as the calls come.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow};
use pasta::variant::Header;
use pasta::variant::io::writer::{IndexRequest, OutputType, WriteOptions, Writer};
use snv_deepvariant::assemble::Record;
use snv_deepvariant::calls::Filter;
use snv_deepvariant::vcf::{Contig, FileKind, Records};

use super::phases_calls;
use crate::settings::RunArgs;

/// The calls.
pub(super) const VCF: &str = "merge_output.vcf.gz";

/// The calls and everything between them.
pub(super) const GVCF: &str = "merge_output.gvcf.gz";

/// The calls phased along whole contigs.
pub(super) const PHASED: &str = "phased_merge_output.vcf.gz";

/// The calls as the phaser reads them, in a run's directory for what it does not keep.
pub(super) const TO_PHASE: &str = "to_phase.vcf.gz";

/// A VCF or gVCF that is being written.
struct File {
    kind: FileKind,
    writer: Writer,
    records: Records,
    path: PathBuf,
}

/// The index beside a file.
fn index(path: &Path) -> PathBuf {
    path.with_added_extension("tbi")
}

/// Moves the file `name` and its index from one directory to another, now that it is complete.
pub(super) fn deliver(name: &str, from: &Path, to: &Path) -> Result<()> {
    for path in [PathBuf::from(name), index(Path::new(name))] {
        let (from, to) = (from.join(&path), to.join(&path));
        fs::rename(&from, &to).with_context(|| format!("moving {} to {}", from.display(), to.display()))?;
    }
    Ok(())
}

impl File {
    fn create(path: PathBuf, header: &Header, kind: FileKind, threads: usize) -> Result<Self> {
        let options = WriteOptions { output_type: OutputType::VcfBgzf, level: None, threads };
        let context = || format!("writing {}", path.display());
        let mut writer = Writer::create(Some(&path), &options).with_context(context)?;
        writer.request_index(IndexRequest { path: index(&path), min_shift: 0 })?;
        writer.write_header(header).with_context(context)?;
        Ok(Self { kind, writer, records: Records::default(), path })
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
        Ok(())
    }
}

/// The files a run writes as it calls.
pub(super) struct Files {
    header: Header,
    /// The VCF, and what is to be phased.
    vcfs: Vec<File>,
    gvcf: Option<File>,
    /// Whether the VCF has the candidates that turned out not to be variants too.
    all_calls: bool,
    /// The calls with a variant so far.
    pub(super) variants: u64,
}

impl Files {
    /// Creates the files `args` ask for in the directory `tmp`, and [`TO_PHASE`] if the calls are to
    /// be phased.
    pub(super) fn create(args: &RunArgs, tmp: &Path, header: &str, threads: usize) -> Result<Self> {
        let header = Header::parse(header.as_bytes()).map_err(|e| anyhow!("the VCF header: {e}"))?;
        // Compression is a small part of the work, but on one thread it would hold up the rest.
        let threads = threads.div_ceil(4);
        let file = |name: &str, kind| File::create(tmp.join(name), &header, kind, threads);
        let mut vcfs = vec![file(VCF, FileKind::Vcf)?];
        if phases_calls(args) {
            vcfs.push(file(TO_PHASE, FileKind::Unphased)?);
        }
        let gvcf = args.gvcf.on().then(|| file(GVCF, FileKind::Gvcf)).transpose()?;
        Ok(Self { vcfs, gvcf, all_calls: args.print_ref_calls, header, variants: 0 })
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
                for vcf in self.vcfs.iter_mut().filter(|_| self.all_calls || is_variant) {
                    vcf.records.push_call(contig, call, vcf.kind);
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
        self.vcfs.iter_mut().chain(&mut self.gvcf).try_for_each(|file| file.write(&self.header))
    }

    /// Completes the files.
    pub(super) fn finish(mut self) -> Result<()> {
        self.write()?;
        self.vcfs.into_iter().chain(self.gvcf).try_for_each(File::finish)
    }
}

//! lrpipe-snv: small variant calling from long reads (a Rust port of Clair3 2.0.3), as a
//! library so that `lrpipe snv` runs it; [`cli::main`] takes its command line. With `--caller
//! deepvariant` it calls as DeepVariant 1.10.0 does instead.

mod chunk;
pub mod cli;
mod contigs;
mod deepvariant;
mod genotyping;
mod gvcf;
mod parallel;
mod pipeline;
mod python;
mod rescore;
mod settings;

pub use contigs::is_default_contig;
pub use deepvariant::DeepVariantModel;

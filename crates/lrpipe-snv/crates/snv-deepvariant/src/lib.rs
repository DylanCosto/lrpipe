//! DeepVariant 1.10.0's small variant calling from PacBio HiFi reads, in Rust.

pub mod alleles;
pub mod assemble;
pub mod calls;
mod conflicts;
pub mod gvcf;
mod math;
pub mod phase_sets;
pub mod phasing;
pub mod pileup;
pub mod reads;
pub mod realign;
pub mod regions;
pub mod rng;
pub mod small_model;
pub mod vcf;

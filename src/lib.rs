#![forbid(unsafe_code)]
//! Rust translation of the Lighter sequencing read error corrector.
//!
//! [`run`] corrects FASTA and FASTQ files, [`run_in_memory`] corrects reads that
//! are already loaded, and [`Corrector`] separates training from correction.

// These modules mirror the upstream files, including parts its driver never uses.
#[allow(dead_code)]
mod bloom_filter;
mod error_correction;
mod error_correction_h;
#[allow(dead_code)]
mod file;
mod get_kmers;
mod get_kmers_h;
#[allow(dead_code)]
mod kmer_code;
#[allow(dead_code)]
mod old_bloom_filter;
mod reads;
#[allow(dead_code)]
mod store;
mod utils;

#[path = "main.rs"]
mod driver;

#[cfg(feature = "cli")]
pub use driver::run_cli;
pub use driver::{run, run_in_memory, CorrectionConfig, Corrector, Options, Summary, MAX_THREADS};
pub use reads::{Read, TrainingReads, MAX_BASES};

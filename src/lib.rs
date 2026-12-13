//! # rustyspector — library crate root
//!
//! Core library modules for long-read genome assembly evaluation and
//! error correction, ported from Inspector (<https://github.com/Maggi-Chen/Inspector>).
//!
//! ## Module map
//! - [`fasta`]      — read FASTA/`.gz` assemblies into memory.
//! - [`contig`]     — contig-length statistics (N50, totals, `valid_contig.fa`).
//! - [`mapping`]    — run minimap2/samtools and summarise read alignments.
//! - [`structural`] — detect large structural assembly errors from the BAM.
//! - [`base_error`] — detect small-scale (base-level) errors via mpileup.
//! - [`reference`]  — optional `--ref` contig-to-reference evaluation mode.
//! - [`pyfmt`]      — format floats byte-for-byte like CPython's `repr()`.
//! - [`tools`]      — external binary resolution and startup preflight checks.
//! - [`correct`]    — assembly error correction (`rustyspector-correct`).

pub mod base_error;
pub mod contig;
pub mod correct;
pub mod fasta;
pub mod mapping;
pub mod pyfmt;
pub mod reference;
pub mod structural;
pub mod tools;

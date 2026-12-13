//! Assembly-error **correction** — the `inspector_correct` library side.
//!
//! Ports `inspector-correct.py` / `denovo_correct.py`. Correction has two
//! stages that run per contig: fix small **base** errors (cheap, deterministic),
//! then fix **structural** errors by locally re-assembling the region with Flye
//! and splicing the result back in. This module is the per-contig orchestrator;
//! the two `pub mod`s below hold the actual work.

use std::path::Path;

pub mod base;
pub mod structural;

/// Correct one contig: base errors, then (if any) structural errors.
///
/// Port of `error_correction_large` (denovo_correct.py:377-391). The per-contig
/// log lines and `contig_corrected_<ctg>.fa` file are dropped here since the
/// driver collects results in memory and writes one combined output file.
///
/// Note the argument types: `&str`/`&[String]`/`&Path` are **borrows** (we only
/// read them, so we don't take ownership), while `snpset: Vec<String>` is taken
/// **by value** because `base_correction` sorts and filters it in place and
/// hands an owned, cleaned-up copy back.
#[allow(clippy::too_many_arguments)]
pub fn error_correction_large(
    ctg: &str,
    oldseq: &str,
    aeset: &[String],
    snpset: Vec<String>,
    bam: &Path,
    out: &Path,
    datatype: &str,
    thread: usize,
    flyetimeout: u64,
) -> String {
    let flye_bin = crate::tools::resolve_tool(None, "INSPECTOR_FLYE", "flye");
    let minimap2_bin = crate::tools::resolve_tool(None, "INSPECTOR_MINIMAP2", "minimap2");
    error_correction_large_with_tools(
        ctg,
        oldseq,
        aeset,
        snpset,
        bam,
        out,
        datatype,
        thread,
        flyetimeout,
        &flye_bin,
        &minimap2_bin,
    )
}

/// Correct one contig with explicit `flye` and `minimap2` binary paths.
#[allow(clippy::too_many_arguments)]
pub fn error_correction_large_with_tools(
    ctg: &str,
    oldseq: &str,
    aeset: &[String],
    snpset: Vec<String>,
    bam: &Path,
    out: &Path,
    datatype: &str,
    thread: usize,
    flyetimeout: u64,
    flye_bin: &str,
    minimap2_bin: &str,
) -> String {
    let _ = ctg;
    let (newseq, snpset) = base::base_correction(oldseq, snpset); // py:379
    if aeset.is_empty() {
        return newseq;
    }
    let aeset2 = structural::findpos_with_flye(
        aeset,
        &snpset,
        bam,
        out,
        datatype,
        thread,
        flyetimeout,
        flye_bin,
    ); // py:381
    if aeset2.is_empty() {
        return newseq;
    }
    let (newseq, _numcorr) =
        structural::ae_correction_with_minimap2(newseq, &aeset2, out, minimap2_bin); // py:383
    newseq
}

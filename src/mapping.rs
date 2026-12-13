//! Read-to-contig mapping and alignment summary.
//!
//! Mirrors the read-mapping stage of Inspector:
//!   * align reads to `valid_contig.fa` with **minimap2**, sort+index with
//!     **samtools** (the original shells out to these exact tools, so we do too
//!     — reimplementing a spliced-alignment mapper would be a project in itself),
//!   * then compute the "Read to Contig alignment" summary block by reading the
//!     sorted BAM, replicating debreak_detect's per-contig counters:
//!       - `maplength` = sum of primary-alignment read lengths,
//!       - `readnum`   = number of primary alignments (= mapped reads),
//!       - `splitread` = primary alignments carrying an SA tag with MAPQ > 50.
//!
//!   Mean depth = mapped bases / contig length; mapping/split rates as percents.
//!
//! ## File-format background (systems context)
//! A **BAM** file is the binary form of SAM: alignment records compressed with
//! **BGZF** — gzip split into independently-decompressible ~64 KiB blocks. That
//! block structure is what lets us decompress in parallel (below). We read BAM
//! with the pure-Rust `noodles` crates rather than shelling out to samtools for
//! parsing, so the hot loop stays in-process.

use std::collections::HashSet;
use std::fs;
use std::num::NonZeroUsize;
use std::path::Path;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::alignment::record::data::field::Tag;

use crate::contig::ContigInfo;
use crate::tools::{run_shell, shell_quote};

/// Align each read file to the contigs and produce a sorted, indexed BAM.
pub fn run_mapping(
    outpath: &Path,
    reads: &[String],
    threads: usize,
    minimap2_bin: &str,
    samtools_bin: &str,
) -> std::io::Result<()> {
    let contigs = outpath.join("valid_contig.fa");
    let mut parts: Vec<String> = Vec::new();
    for (i, read) in reads.iter().enumerate() {
        let bam_i = outpath.join(format!("read_to_contig_{}.bam", i + 1));
        let cmd = format!(
            "{m} -a -Q -N 1 -I 10G -K 2g -t {t} {c} {r} | {s} sort -@ {t} -o {o}",
            m = shell_quote(minimap2_bin),
            s = shell_quote(samtools_bin),
            t = threads,
            c = shell_quote(contigs.to_str().unwrap()),
            r = shell_quote(read),
            o = shell_quote(bam_i.to_str().unwrap()),
        );
        run_shell(&cmd)?;
        parts.push(bam_i.to_str().unwrap().to_string());
    }

    let merged = outpath.join("read_to_contig.bam");
    if parts.len() > 1 {
        run_shell(&format!(
            "{} merge -f {} {}",
            shell_quote(samtools_bin),
            shell_quote(merged.to_str().unwrap()),
            parts
                .iter()
                .map(|p| shell_quote(p))
                .collect::<Vec<_>>()
                .join(" "),
        ))?;
        for p in &parts {
            let _ = fs::remove_file(p);
        }
    } else {
        fs::rename(&parts[0], &merged)?;
    }
    run_shell(&format!(
        "{} index {}",
        shell_quote(samtools_bin),
        shell_quote(merged.to_str().unwrap())
    ))?;
    Ok(())
}

/// Read the sorted BAM and append the alignment summary block.
/// Returns the mean depth (cov), used downstream to set error thresholds.
pub fn mapping_info(outpath: &Path, info: &ContigInfo, min_ae: u64) -> std::io::Result<f64> {
    let bam_path = outpath.join("read_to_contig.bam");
    // Multithreaded BGZF decode: the summary scan is a pure reduction over every
    // record (sums/counts), so parallel block decompression preserves the result
    // exactly while removing the single-thread inflate bottleneck on the 28GB BAM.
    let workers = NonZeroUsize::new(rayon::current_num_threads().max(1)).unwrap();
    let file = fs::File::open(&bam_path)?;
    let mt = bgzf::io::MultithreadedReader::with_worker_count(workers, file);
    let mut reader = bam::io::Reader::from(mt);
    let header = reader.read_header()?;

    // Which reference ids are "large" contigs (>= min_contig_length_assemblyerror).
    // Keyed by raw bytes since BAM reference names are byte strings.
    let large_names: HashSet<Vec<u8>> = info
        .large_contigs
        .iter()
        .map(|s| s.as_bytes().to_vec())
        .collect();

    let mut maplen: u64 = 0;
    let mut readnum: u64 = 0;
    let mut split: u64 = 0;
    let mut maplen_l: u64 = 0;
    let mut readnum_l: u64 = 0;
    let mut split_l: u64 = 0;
    let mut unmapped: u64 = 0;

    for result in reader.records() {
        let record = result?;
        // SAM "flags" are a 16-bit field where each bit is one boolean property
        // of the alignment (unmapped, reverse-strand, secondary, …). `noodles`
        // wraps the bit tests in named methods so we don't hand-mask bits like
        // `flags & 0x4`. We skip unmapped reads and count only PRIMARY
        // alignments: a read can also have "secondary" (alternative) and
        // "supplementary" (chimeric split-piece) records, which would
        // double-count if included.
        let flags = record.flags();
        if flags.is_unmapped() {
            unmapped += 1;
            continue;
        }
        if flags.is_secondary() || flags.is_supplementary() {
            continue;
        }
        let qlen = record.sequence().len() as u64;
        let mapq = record.mapping_quality().map(|q| q.get()).unwrap_or(0);
        let has_sa = record.data().get(&Tag::OTHER_ALIGNMENTS).is_some();
        let is_split = has_sa && mapq > 50;

        maplen += qlen;
        readnum += 1;
        if is_split {
            split += 1;
        }

        // Is this contig a "large" one?
        if let Some(Ok(ref_id)) = record.reference_sequence_id()
            && let Some((name, _)) = header.reference_sequences().get_index(ref_id)
        {
            let name_bytes: &[u8] = name.as_ref();
            if large_names.contains(name_bytes) {
                maplen_l += qlen;
                readnum_l += 1;
                if is_split {
                    split_l += 1;
                }
            }
        }
    }

    let total = readnum + unmapped;
    let mut out = String::new();
    out.push_str("Read to Contig alignment:\n");
    if total == 0 || info.total_length == 0 {
        // Match Python: nothing more is written, depth is 0.
        append(outpath, &out)?;
        return Ok(0.0);
    }

    // Rates are rounded to 2 decimals; depth to 4. Replicates Python's
    // round(10000*x)/100 and round(10000*x)/10000.
    out.push_str(&format!(
        "Mapping rate /%\t{}\n",
        pyfloat(r2(readnum as f64 / total as f64))
    ));
    out.push_str(&format!(
        "Split-read rate /%\t{}\n",
        pyfloat(r2(split as f64 / readnum as f64))
    ));
    let cov = r4(maplen as f64 / info.total_length as f64);
    out.push_str(&format!("Depth\t{}\n", pyfloat(cov)));

    let mut cov_large = cov;
    if readnum_l > 0 && info.total_length_large > 0 {
        out.push_str(&format!(
            "Mapping rate in large contigs /%\t{}\n",
            pyfloat(r2(readnum_l as f64 / total as f64))
        ));
        out.push_str(&format!(
            "Split-read rate in large contigs /%\t{}\n",
            pyfloat(r2(split_l as f64 / readnum_l as f64))
        ));
        cov_large = r4(maplen_l as f64 / info.total_length_large as f64);
        // Note: original has a typo "conigs"; keep it for byte-identical output.
        out.push_str(&format!(
            "Depth in large conigs\t{}\n\n\n",
            pyfloat(cov_large)
        ));
    }
    let _ = min_ae;
    append(outpath, &out)?;
    Ok(cov_large)
}

// round(10000*x)/100  -> percentage with 2 decimals
fn r2(x: f64) -> f64 {
    (10000.0 * x).round() / 100.0
}
// round(10000*x)/10000 -> value with up to 4 decimals
fn r4(x: f64) -> f64 {
    (10000.0 * x).round() / 10000.0
}

/// Format an f64 like Python's str(): shortest round-trip, but always keep a
/// decimal point (so 100.0 prints "100.0", not "100").
fn pyfloat(x: f64) -> String {
    let s = format!("{}", x);
    if s.contains('.') || s.contains('e') || s.contains("inf") || s.contains("NaN") {
        s
    } else {
        format!("{}.0", s)
    }
}

fn append(outpath: &Path, text: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    f.write_all(text.as_bytes())
}

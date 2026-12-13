//! Contig continuity statistics — N50, contig counts, total lengths.
//!
//! A genome assembly is a set of *contigs* (contiguous sequences). Their length
//! distribution is the first-pass quality signal: **N50** is the length `L`
//! such that half of all assembled bases lie in contigs ≥ `L` (bigger N50 =
//! more contiguous assembly). This module reproduces Inspector's `simple()`
//! and writes `valid_contig.fa`, `contig_length_info`, and the contig block of
//! `summary_statistics`.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::fasta::read_fasta;

/// Result of the contig scan, mirroring the tuple the Python `simple()` returns.
/// Only the fields used by downstream steps are kept.
///
/// Each `Vec` owns its contents. We hand this whole struct back to `main`,
/// which passes borrows of the individual vectors into the later stages — so
/// the data is allocated once here and never copied again.
pub struct ContigInfo {
    pub all_contigs: Vec<String>,
    pub map_contigs: Vec<String>,   // contigs >= min_contig_length
    pub large_contigs: Vec<String>, // contigs >= min_contig_length_assemblyerror
    pub large_contig_len: Vec<(String, u64)>, // (name, length) for large contigs, input order
    pub total_length: u64,          // sum over map_contigs
    pub total_length_large: u64,    // sum over large_contigs
    pub longest_contig: String,     // name of longest contig across all input contigs
}

/// Compute contig statistics and write the three output files into `outpath`.
pub fn simple(
    contigfiles: &[String],
    outpath: &Path,
    min_size: u64,
    min_size_ae: u64,
) -> std::io::Result<ContigInfo> {
    // Two input files => haploid mode: names get a HAP_<n>_ prefix.
    let haploid = contigfiles.len() == 2;

    // BufWriter batches many small `writeln!`s into few large `write()` syscalls;
    // for a FASTA with millions of lines this is a large speedup. It MUST be
    // `.flush()`ed (or dropped) before the file is considered complete — see the
    // explicit flushes below.
    let mut valid = BufWriter::new(File::create(outpath.join("valid_contig.fa"))?);
    let mut lengths: Vec<u64> = Vec::new();
    let mut length_info: Vec<String> = Vec::new();

    let mut all_contigs = Vec::new();
    let mut map_contigs = Vec::new();
    let mut large_contigs = Vec::new();
    let mut large_contig_len: Vec<(String, u64)> = Vec::new();
    let mut total_length: u64 = 0;
    let mut total_length_large: u64 = 0;
    let mut max_len: u64 = 0;
    let mut longest_contig = String::new();

    for (idx, path) in contigfiles.iter().enumerate() {
        let hap_num = idx + 1;
        for record in read_fasta(path)? {
            // Inspector keys contigs by the first whitespace-delimited token.
            let mut name = record.name;
            if haploid {
                name = format!("HAP_{}_{}", hap_num, name);
            }
            let len = record.seq.len() as u64;
            if len > max_len {
                max_len = len;
                longest_contig = name.clone();
            }

            // `.clone()` here is deliberate: `name` is used by several vectors
            // *and* possibly written to the FASTA below, so each collection
            // needs its own owned copy. (The very last use could `move` instead,
            // but cloning a short contig name is cheap and keeps the code
            // uniform — a readability-over-micro-optimisation call.)
            all_contigs.push(name.clone());
            lengths.push(len);
            length_info.push(format!("{}\t{}", name, len));

            if len >= min_size {
                writeln!(valid, ">{}\n{}", name, record.seq)?;
                total_length += len;
                map_contigs.push(name.clone());
            }
            if len >= min_size_ae {
                large_contigs.push(name.clone());
                large_contig_len.push((name.clone(), len));
                total_length_large += len;
            }
        }
    }
    valid.flush()?;

    // contig_length_info keeps input order.
    let mut lif = BufWriter::new(File::create(outpath.join("contig_length_info"))?);
    for line in &length_info {
        writeln!(lif, "{}", line)?;
    }
    lif.flush()?;

    // Sort descending. `sort_unstable_by` is the faster sort (no allocation, no
    // stability guarantee); order of equal-length contigs doesn't matter for
    // N50, so we don't pay for a stable sort. The closure `|a, b| b.cmp(a)`
    // reverses the usual `a.cmp(b)` to get descending order.
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let sum: u64 = lengths.iter().sum();

    // N50: walk the descending lengths accumulating a running total; the first
    // contig at which the cumulative sum reaches half of `sum` is the N50.
    // Integer division `sum / 2` matches Python's `sum//2`, and we compare with
    // `>=` (Python's exact rule) — the alternate `>` version below yields the
    // subtly different "N50 of contigs >1Mbp" figure.
    let half = sum / 2;
    let mut n50 = 0u64;
    let mut acc = 0u64;
    for &c in &lengths {
        acc += c;
        if acc >= half {
            n50 = c;
            break;
        }
    }

    // length_ae uses a strict > comparison (note: differs from the >= used above).
    let length_ae: Vec<u64> = lengths
        .iter()
        .copied()
        .filter(|&c| c > min_size_ae)
        .collect();
    let sum_ae: u64 = length_ae.iter().sum();

    let mut f = BufWriter::new(File::create(outpath.join("summary_statistics"))?);
    writeln!(f, "Statics of contigs:")?;
    writeln!(f, "Number of contigs\t{}", lengths.len())?;
    writeln!(
        f,
        "Number of contigs > {} bp\t{}",
        min_size,
        map_contigs.len()
    )?;
    writeln!(
        f,
        "Number of contigs >{} bp\t{}",
        min_size_ae,
        length_ae.len()
    )?;
    writeln!(f, "Total length\t{}", sum)?;
    writeln!(
        f,
        "Total length of contigs > {} bp\t{}",
        min_size, total_length
    )?;
    writeln!(f, "Total length of contigs >{}bp\t{}", min_size_ae, sum_ae)?;

    // Python aborts here when no contigs are present; we surface it as an error.
    if lengths.is_empty() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "No contigs found. Check if input file is empty or --min_contig_length too high.",
        ));
    }

    writeln!(f, "Longest contig\t{}", lengths[0])?;
    if lengths.len() > 1 {
        writeln!(f, "Second longest contig length\t{}", lengths[1])?;
    }
    writeln!(f, "N50\t{}", n50)?;

    // "N50 of contigs >1Mbp" — despite the label, Python recomputes over all
    // lengths but with a strict > comparison, so it can differ from N50 above.
    let mut n50b = 0u64;
    let mut acc = 0u64;
    for &c in &lengths {
        acc += c;
        if acc > half {
            n50b = c;
            break;
        }
    }
    write!(f, "N50 of contigs >1Mbp\t{}\n\n\n", n50b)?;
    f.flush()?;

    Ok(ContigInfo {
        all_contigs,
        map_contigs,
        large_contigs,
        large_contig_len,
        total_length,
        total_length_large,
        longest_contig,
    })
}

#[cfg(test)]
mod tests {
    use std::io::Write;

    // N50 / total-length math on a tiny synthetic assembly.
    #[test]
    fn contig_stats_small() {
        let dir = std::env::temp_dir().join("insprust_test_contig");
        let _ = std::fs::create_dir_all(&dir);
        let fa = dir.join("c.fa");
        // Three contigs: 6, 4, 2 bp. total=12, half=6.
        // N50 (>=): cumulative 6 reaches 6 -> 6. N50b (>): cumulative 6+4=10 -> 4.
        let mut f = std::fs::File::create(&fa).unwrap();
        writeln!(f, ">a\nAAAAAA\n>b\nCCCC\n>c\nGG").unwrap();
        drop(f);

        let info = super::simple(&[fa.to_str().unwrap().to_string()], &dir, 3, 5).unwrap();
        assert_eq!(info.map_contigs.len(), 2); // >=3bp: a,b
        assert_eq!(info.large_contigs.len(), 1); // >=5bp: a
        assert_eq!(info.total_length, 10); // 6+4
        let summary = std::fs::read_to_string(dir.join("summary_statistics")).unwrap();
        assert!(summary.contains("N50\t6\n"), "summary was:\n{summary}");
        assert!(
            summary.contains("N50 of contigs >1Mbp\t4\n"),
            "summary was:\n{summary}"
        );
    }
}

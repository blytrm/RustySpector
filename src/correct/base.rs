//! Base-error correction — rebuild a contig sequence with small-scale fixes
//! applied (substitutions, and short insertions/deletions called "SmallExpansion"
//! / "SmallCollapse"). Rust port of denovo_correct.py:9-53 (`sort_snp`,
//! `get_snpcut_start`, `get_snpcut_end`, `base_correction`).
//!
//! Each error is one tab-separated `small_scale_error.bed` row; the helpers
//! below pull typed fields out of that row by column index.

/// Return column `i` (0-based) of a tab-separated row as a string slice.
///
/// Returns a borrow (`&str`) into the input — no allocation. `.nth(i)` consumes
/// the iterator up to index `i`; `unwrap_or("")` yields "" for a missing column
/// instead of panicking, matching Python's tolerance for short rows.
fn col(snp: &str, i: usize) -> &str {
    snp.split('\t').nth(i).unwrap_or("")
}

/// Return column `i` parsed as an `i64`, defaulting to 0 if absent/unparsable
/// (mirrors Python's `int(...)` on well-formed rows while staying panic-free).
fn coli(snp: &str, i: usize) -> i64 {
    col(snp, i).parse().unwrap_or(0)
}

// get_snpcut_start (denovo_correct.py:12-16).
fn snpcut_start(snp: &str) -> i64 {
    match col(snp, 7) {
        "BaseSubstitution" | "SmallCollapse" => coli(snp, 1) + 1,
        _ => coli(snp, 2) + 1,
    }
}

// get_snpcut_end (denovo_correct.py:18-22).
fn snpcut_end(snp: &str) -> i64 {
    if col(snp, 7) == "BaseSubstitution" {
        coli(snp, 1)
    } else {
        coli(snp, 1) + 1
    }
}

/// Emulate Python's forgiving `ctgseq[start:end]` slice on a byte slice.
///
/// Rust slicing (`&s[start..end]`) **panics** on out-of-bounds or inverted
/// ranges; Python silently clamps and returns empty. Since we're matching
/// Python's behaviour exactly, we clamp both indices into `0..=len` with
/// `.clamp()` and return an empty slice when `start >= end`. We operate on
/// `&[u8]` (raw bytes) not `&str` because DNA is ASCII and byte indices from the
/// BED file are byte offsets — slicing a `&str` at a non-char-boundary panics.
fn py_slice(s: &[u8], start: i64, end: i64) -> &[u8] {
    let len = s.len() as i64;
    let start = start.clamp(0, len) as usize;
    let end = end.clamp(0, len) as usize;
    if start >= end {
        &[] // empty slice literal; its lifetime is 'static, so it fits any caller.
    } else {
        &s[start..end]
    }
}

/// Rust port of base_correction (denovo_correct.py:24-53). Returns the
/// corrected sequence and the sorted+filtered snpset (needed later by
/// structural correction for shift computation).
pub fn base_correction(ctgseq: &str, mut snpset: Vec<String>) -> (String, Vec<String>) {
    snpset.sort_by_key(|s| coli(s, 1)); // sort_snp: sort by int(col1)

    // Drop overlapping SmallExpansion + BaseSubstitution adjacent pairs (lines 28-31).
    let mut bad: Vec<String> = Vec::new();
    for i in 0..snpset.len().saturating_sub(1) {
        let (a, b) = (&snpset[i], &snpset[i + 1]);
        if b.contains("BaseSubstitution") && a.contains("SmallExpansion") {
            let overlap = coli(b, 2).min(coli(a, 2) + 1) - coli(b, 1).max(coli(a, 1) + 1);
            if overlap > 0 {
                bad.push(a.clone());
                bad.push(b.clone());
            }
        }
    }
    let snpset: Vec<String> = snpset.into_iter().filter(|c| !bad.contains(c)).collect();

    if snpset.is_empty() {
        return (ctgseq.to_string(), snpset);
    }

    let bytes = ctgseq.as_bytes();
    // Pre-allocate roughly the final size to avoid repeated re-allocations as we
    // push bytes. The corrected sequence is close to the original length, so
    // `with_capacity(len)` is a good one-shot reservation (a small, safe
    // performance win — the classic "size your Vec up front" idiom).
    let mut newseq = Vec::with_capacity(bytes.len());
    // Reconstruct the sequence as alternating [unchanged block][replacement]:
    // for each error we copy the untouched bytes since the previous error, then
    // emit this error's replacement text.
    for i in 0..snpset.len() {
        let start = if i > 0 {
            snpcut_start(&snpset[i - 1])
        } else {
            0
        };
        let end = snpcut_end(&snpset[i]);
        newseq.extend_from_slice(py_slice(bytes, start, end));
        let ins = match col(&snpset[i], 7) {
            "SmallExpansion" => "",
            "BaseSubstitution" | "SmallCollapse" => col(&snpset[i], 4),
            _ => {
                eprintln!("Warning: Possible error in small-error correction.");
                ""
            }
        };
        newseq.extend_from_slice(ins.as_bytes());
    }
    let tail_start = snpcut_start(&snpset[snpset.len() - 1]);
    newseq.extend_from_slice(py_slice(bytes, tail_start, bytes.len() as i64));

    // `from_utf8` validates the bytes are valid UTF-8 and returns a `Result`.
    // The `.unwrap()` is safe here: inputs are ASCII DNA (A/C/G/T/N and the
    // like), so the reconstructed bytes are always valid UTF-8 — the only way
    // this could fail is a bug upstream, which we'd want to surface loudly.
    (String::from_utf8(newseq).unwrap(), snpset)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Hand-traced against denovo_correct.py's base_correction: a 60bp contig
    // (10bp blocks of A,C,G,T,A,C) with a BaseSubstitution, a SmallExpansion,
    // a SmallCollapse, and a bad adjacent SmallExpansion+BaseSubstitution
    // overlapping pair (positions 45-47/46-47) that must be dropped.
    #[test]
    fn base_matches_python() {
        let ctgseq = "AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTTAAAAAAAAAACCCCCCCCCC";
        assert_eq!(ctgseq.len(), 60);

        let snpset = vec![
            "ctg1\t5\t6\tA\tX\t10\t10\tBaseSubstitution".to_string(),
            "ctg1\t25\t26\tG\t-\t5\t10\tSmallExpansion".to_string(),
            "ctg1\t34\t35\t-\tTT\t5\t10\tSmallCollapse".to_string(),
            "ctg1\t45\t47\tGT\t-\t5\t10\tSmallExpansion".to_string(),
            "ctg1\t46\t47\tT\tY\t10\t10\tBaseSubstitution".to_string(),
        ];

        let (newseq, filtered) = base_correction(ctgseq, snpset);

        assert_eq!(
            newseq,
            "AAAAAXAAAACCCCCCCCCCGGGGGGGGGTTTTTTTTTTTTAAAAAAAAAACCCCCCCCCC"
        );
        assert_eq!(
            filtered,
            vec![
                "ctg1\t5\t6\tA\tX\t10\t10\tBaseSubstitution".to_string(),
                "ctg1\t25\t26\tG\t-\t5\t10\tSmallExpansion".to_string(),
                "ctg1\t34\t35\t-\tTT\t5\t10\tSmallCollapse".to_string(),
            ]
        );
    }
}

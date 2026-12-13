//! Small-scale (base-level) error detection.
//!
//! Where the assembly disagrees with what the reads say at single-base
//! resolution. We generate a *pileup* (via `samtools mpileup`: for each contig
//! position, the stack of read bases aligned there) and look for three error
//! types:
//!   - **base substitutions** — a non-reference base supported by enough reads,
//!   - **small expansions**   — bases in the contig that reads delete,
//!   - **small collapses**    — bases reads insert that the contig is missing.
//!
//! Each candidate is then confirmed with a one-sided **binomial test**: given
//! `depth` reads covering the position and an expected error/allele proportion
//! `p`, how surprising is it to see `nread` supporting reads? If `P(X ≥ nread)`
//! is below a datatype-dependent cutoff, it's a real error.
//!
//! ## Why we reimplement the statistics
//! The Python tool uses SciPy/statsmodels for the binomial test. To avoid a
//! heavyweight dependency (and to keep the numbers byte-comparable) we compute
//! the binomial survival function ourselves from the PMF, and the PMF from
//! `ln_gamma` (log-gamma) — working in log-space so the huge factorials in
//! `C(n, k)` never overflow. See `binom_sf_ge` / `binom_pmf` / `ln_gamma`.

use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

use rayon::prelude::*;

use crate::contig::ContigInfo;
use crate::tools::{run_shell, shell_quote};

/// A raw small-scale error candidate (one line of the per-contig bed).
///
/// We carry the pre-formatted output `line` alongside the two numbers the
/// binomial test needs (`nread`, `depth`) and a `kind` tag. Storing the
/// formatted line now keeps the later filter loop trivial — it just appends a
/// p-value column.
struct Candidate {
    line: String, // columns 1..=8, tab-separated, exactly as Python writes them
    nread: u64,
    depth: u64,
    kind: Kind,
}

/// The three small-scale error categories.
///
/// A field-less `enum` is Rust's tagged union: a `Kind` value is exactly one of
/// these variants, and `match` on it below is checked for exhaustiveness by the
/// compiler — add a fourth variant and every `match` that forgot it fails to
/// build. Much safer than passing around a magic string or integer.
enum Kind {
    Substitution,
    Expansion,
    Collapse,
}

/// Detect small-scale errors for all evaluated contigs. Returns
/// (number_of_errors, valid_contig_bases) for use in the QV calculation.
pub fn detect(
    outpath: &Path,
    info: &ContigInfo,
    cov: f64,
    datatype: &str,
    samtools_bin: &str,
    min_depth: Option<f64>,
    pvalue_override: Option<f64>,
) -> std::io::Result<(u64, u64)> {
    // Thresholds mirror inspector.py: getsnv is called with mincount=cov*2/5,
    // maxcov=cov*2, and mindepth defaulted to maxcov/10 unless overridden.
    let maxcov = cov * 2.0;
    let mincount = cov * 2.0 / 5.0;
    let mindepth = min_depth.unwrap_or(maxcov / 10.0);

    // samtools faidx is required for mpileup with -f.
    run_shell(&format!(
        "{} faidx {}",
        shell_quote(samtools_bin),
        shell_quote(outpath.join("valid_contig.fa").to_str().unwrap())
    ))?;

    let per_contig: Vec<(Vec<Candidate>, u64)> = info
        .map_contigs
        .par_iter()
        .map(|chrom| getsnv(outpath, chrom, mincount, maxcov, mindepth, samtools_bin))
        .collect::<std::io::Result<Vec<_>>>()?;

    let mut all_candidates: Vec<Candidate> = Vec::new();
    let mut validbase_total: u64 = 0;
    for (cands, validbase) in per_contig {
        validbase_total += validbase;
        all_candidates.extend(cands);
    }

    let nerr = count_baseerror(
        outpath,
        &all_candidates,
        info.total_length,
        datatype,
        cov,
        pvalue_override,
    )?;
    Ok((nerr, validbase_total))
}

/// Per-contig pileup scan. Mirrors `getsnv()`.
fn getsnv(
    outpath: &Path,
    chrom: &str,
    mincount: f64,
    maxcov: f64,
    mindepth: f64,
    samtools_bin: &str,
) -> std::io::Result<(Vec<Candidate>, u64)> {
    // Include a hash of the full contig name so two contigs that sanitize to the
    // same string get distinct pileup files (they now run concurrently).
    let pileup = outpath.join(format!(
        "base_{}_{:x}.pileup",
        sanitize(chrom),
        name_hash(chrom)
    ));
    run_shell(&format!(
        "{samtools} mpileup -Q 0 {bam} -r {chrom} -o {out} -f {fa} 2>/dev/null",
        samtools = shell_quote(samtools_bin),
        bam = shell_quote(outpath.join("read_to_contig.bam").to_str().unwrap()),
        chrom = shell_quote(chrom),
        out = shell_quote(pileup.to_str().unwrap()),
        fa = shell_quote(outpath.join("valid_contig.fa").to_str().unwrap()),
    ))?;

    let mut validctgbase: u64 = 0;
    let mut cands: Vec<Candidate> = Vec::new();

    let f = BufReader::new(fs::File::open(&pileup)?);
    for line in f.lines() {
        let raw = line?;
        let cols: Vec<&str> = raw.split('\t').collect();
        if cols.len() < 5 {
            continue;
        }
        let refbase = cols[2];
        let depth: u64 = cols[3].parse().unwrap_or(0);
        let bases_raw = cols[4];

        // Count contig bases with usable depth (excludes 'N' reference).
        // Compare as floats to match Python (mindepth can be fractional).
        if refbase != "N" && mindepth <= depth as f64 && depth as f64 <= maxcov {
            validctgbase += 1;
        }

        // Normalise the pileup base column the same way Python does.
        let info = normalize_pileup(bases_raw);
        let star = info.matches('*').count() as u64;

        // Skip ultra-low or ultra-high coverage positions.
        if (depth as f64) < mincount || (depth as i64 - star as i64) as f64 > maxcov {
            continue;
        }

        let depth_eff = depth - star; // depth reported in the bed
        let min_supp = (mincount).max(depth_eff as f64 * 0.2);

        // --- indels: collapses ('+') and expansions ('-') ---
        let mut ins = info.matches('+').count() as i64;
        let mut dels = info.matches('-').count() as i64;

        if ins as f64 >= min_supp {
            let (seqs, adj) = parse_indels(&info, '+', mincount);
            ins -= adj;
            if ins as f64 >= min_supp {
                let mostf = seqs.last().cloned().unwrap_or_default();
                let pos: u64 = cols[1].parse().unwrap_or(0);
                // SmallCollapse: inserted sequence missing from the contig.
                let line = format!(
                    "{}\t{}\t{}\t-\t{}\t{}\t{}\tSmallCollapse",
                    cols[0],
                    pos - 1,
                    pos,
                    mostf,
                    ins,
                    depth_eff
                );
                cands.push(Candidate {
                    line,
                    nread: ins as u64,
                    depth: depth_eff,
                    kind: Kind::Collapse,
                });
            }
        }
        if dels as f64 >= min_supp {
            let (seqs, adj) = parse_indels(&info, '-', mincount);
            dels -= adj;
            if dels as f64 >= min_supp {
                let mostf = seqs.last().cloned().unwrap_or_default();
                let pos: u64 = cols[1].parse().unwrap_or(0);
                // SmallExpansion: extra bases in the contig deleted by reads.
                let line = format!(
                    "{}\t{}\t{}\t{}\t-\t{}\t{}\tSmallExpansion",
                    cols[0],
                    pos - 1,
                    pos + mostf.len() as u64 - 1,
                    mostf,
                    dels,
                    depth_eff
                );
                cands.push(Candidate {
                    line,
                    nread: dels as u64,
                    depth: depth_eff,
                    kind: Kind::Expansion,
                });
            }
        }

        // --- base substitutions ---
        // Skip positions that are mostly reference-matching ('.'/'*').
        let dotstar = info.matches('.').count() + info.matches('*').count();
        if dotstar as f64 > 0.8 * depth as f64 {
            continue;
        }
        let (mut a, mut t, mut c, mut g) = (
            info.matches('A').count() as i64,
            info.matches('T').count() as i64,
            info.matches('C').count() as i64,
            info.matches('G').count() as i64,
        );
        // Bases that belong to indel sequences must not count as substitutions.
        if raw.contains('+') || info.contains('-') {
            let mut seq = String::new();
            for ch in ['+', '-'] {
                if info.contains(ch) {
                    let (seqs, _) = parse_indels_all(&info, ch);
                    for s in seqs {
                        seq.push_str(&s);
                    }
                }
            }
            a -= seq.matches('A').count() as i64;
            t -= seq.matches('T').count() as i64;
            c -= seq.matches('C').count() as i64;
            g -= seq.matches('G').count() as i64;
        }
        let maxb = a.max(t).max(c).max(g);
        if maxb as f64 >= min_supp {
            // Tie-break order matches Python's sequence of if-statements: A,T,C,G
            // with later matches overwriting earlier (so G wins ties, etc.).
            let mut altbase = 'A';
            if maxb == a {
                altbase = 'A';
            }
            if maxb == t {
                altbase = 'T';
            }
            if maxb == c {
                altbase = 'C';
            }
            if maxb == g {
                altbase = 'G';
            }
            let pos: u64 = cols[1].parse().unwrap_or(0);
            let line = format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\tBaseSubstitution",
                cols[0],
                pos - 1,
                pos,
                refbase,
                altbase,
                maxb,
                depth_eff
            );
            cands.push(Candidate {
                line,
                nread: maxb as u64,
                depth: depth_eff,
                kind: Kind::Substitution,
            });
        }
    }
    let _ = fs::remove_file(&pileup);
    Ok((cands, validctgbase))
}

/// Apply Python's text transforms to the pileup base column:
/// ',' -> '.', strip "^<char>" read-start markers, uppercase a/t/c/g.
fn normalize_pileup(bases: &str) -> String {
    let mut s = String::with_capacity(bases.len());
    let mut chars = bases.chars();
    while let Some(ch) = chars.next() {
        if ch == '^' {
            chars.next(); // drop the mapping-quality char following '^'
            continue;
        }
        let ch = if ch == ',' { '.' } else { ch };
        s.push(match ch {
            'a' => 'A',
            't' => 'T',
            'c' => 'C',
            'g' => 'G',
            other => other,
        });
    }
    s
}

/// Parse indel sequences after each `marker` ('+' or '-'). Only indels whose
/// length is <= mincount/2 are kept; the rest are counted as adjustments to
/// subtract from the supporting-read total. Returns (kept_sequences, adjustment).
fn parse_indels(info: &str, marker: char, mincount: f64) -> (Vec<String>, i64) {
    let cutoff = (mincount as i64) / 2; // Python mincount//2 (int floor)
    let mut seqs = Vec::new();
    let mut adj = 0i64;
    for seg in info.split(marker).skip(1) {
        let (num, rest) = leading_number(seg);
        if num <= cutoff {
            let take = num.max(0) as usize;
            seqs.push(rest.chars().take(take).collect());
        } else {
            adj += 1;
        }
    }
    (seqs, adj)
}

/// Like parse_indels but keeps every indel sequence (used for base subtraction).
fn parse_indels_all(info: &str, marker: char) -> (Vec<String>, i64) {
    let mut seqs = Vec::new();
    for seg in info.split(marker).skip(1) {
        let (num, rest) = leading_number(seg);
        let take = num.max(0) as usize;
        seqs.push(rest.chars().take(take).collect());
    }
    (seqs, 0)
}

/// Read a leading run of decimal digits, returning (value, remainder_after_digits).
fn leading_number(s: &str) -> (i64, &str) {
    let end = s.find(|c: char| !c.is_ascii_digit()).unwrap_or(s.len());
    let num: i64 = s[..end].parse().unwrap_or(0);
    (num, &s[end..])
}

/// Filter candidates by binomial test and write outputs. Mirrors
/// `count_baseerrror()`. Returns the number of confirmed small-scale errors.
fn count_baseerror(
    outpath: &Path,
    candidates: &[Candidate],
    ctg_total_len: u64,
    datatype: &str,
    ave_depth: f64,
    pvalue_override: Option<f64>,
) -> std::io::Result<u64> {
    // Statistical thresholds depend on datatype and mean depth.
    let (propvalue, mut pcutoff, readcutoff) = if datatype == "hifi" {
        (0.5f64, 0.01f64, 0.75f64)
    } else {
        (0.4, 0.05, 0.5)
    };
    if let Some(p) = pvalue_override {
        pcutoff = p;
    } else if datatype == "hifi" {
        if ave_depth < 25.0 {
            pcutoff = 0.02;
        }
        if ave_depth < 15.0 {
            pcutoff = 0.1;
        }
    } else if ave_depth < 25.0 {
        pcutoff = 0.1;
    }

    let mut kept: Vec<String> = Vec::new();
    let (mut snv, mut expansion, mut collapse) = (0u64, 0u64, 0u64);

    for cand in candidates {
        let nread = cand.nread;
        let depth = cand.depth;
        if (nread as f64) < readcutoff * depth as f64 {
            continue;
        }
        // p = sum over i in [nread, depth] of P(X >= i), X ~ Binom(depth, prop).
        let mut p = 0.0f64;
        for i in nread..=depth {
            p += binom_sf_ge(i, depth, propvalue);
        }
        if p < pcutoff {
            kept.push(format!("{}\t{}", cand.line, pyfloat(p)));
            match cand.kind {
                Kind::Substitution => snv += 1,
                Kind::Expansion => expansion += 1,
                Kind::Collapse => collapse += 1,
            }
        }
    }

    let total = kept.len() as u64;
    let per = if ctg_total_len > 0 {
        total as f64 / ctg_total_len as f64 * 1_000_000.0
    } else {
        0.0
    };

    let mut f = fs::File::create(outpath.join("small_scale_error.bed"))?;
    writeln!(
        f,
        "#Contig_Name\tStart_Position\tEnd_Position\tBase_Contig\tBase_Read\tSupporting_Read\tDepth\tType\tPvalue"
    )?;
    for line in &kept {
        writeln!(f, "{}", line)?;
    }

    let mut s = fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    write!(
        s,
        "\n\nSmall-scale assembly error /per Mbp\t{}\nTotal small-scale assembly error\t{}\nBase substitution\t{}\nSmall-scale expansion\t{}\n",
        pyfloat(per),
        total,
        snv,
        expansion
    )?;
    writeln!(s, "Small-scale collapse\t{}", collapse)?;

    Ok(total)
}

/// P(X >= k) for X ~ Binomial(n, p). Matches statsmodels binom_test(.,'larger').
fn binom_sf_ge(k: u64, n: u64, p: f64) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut sum = 0.0;
    for j in k..=n {
        sum += binom_pmf(j, n, p);
    }
    sum
}

fn binom_pmf(k: u64, n: u64, p: f64) -> f64 {
    // Binomial PMF = C(n,k) p^k (1-p)^(n-k). Computed in LOG space:
    //   exp( ln C(n,k) + k·ln p + (n-k)·ln(1-p) )
    // because C(n,k) for depths in the hundreds overflows f64 directly, but its
    // logarithm is tiny. `ln C(n,k) = lnΓ(n+1) − lnΓ(k+1) − lnΓ(n−k+1)` (the
    // gamma function generalises the factorial: Γ(m+1) = m!). We exponentiate
    // only at the very end, once everything is back in a safe range.
    let ln_choose =
        ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64);
    (ln_choose + k as f64 * p.ln() + (n - k) as f64 * (1.0 - p).ln()).exp()
}

/// Lanczos approximation of ln(Gamma(x)) — a compact, accurate way to compute
/// the log-gamma function from a fixed table of coefficients (`C`).
fn ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    #[allow(clippy::excessive_precision)]
    const C: [f64; 9] = [
        0.999_999_999_999_809_93,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // Reflection formula.
        std::f64::consts::PI.ln() - (std::f64::consts::PI * x).sin().ln() - ln_gamma(1.0 - x)
    } else {
        let x = x - 1.0;
        let mut a = C[0];
        let tt = x + G + 0.5;
        for (i, &coef) in C.iter().enumerate().skip(1) {
            a += coef / (x + i as f64);
        }
        0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * tt.ln() - tt + a.ln()
    }
}

/// Format an f64 like Python's repr/str (shortest round-trip, scientific
/// notation for very small/large magnitudes, always a decimal point).
fn pyfloat(x: f64) -> String {
    crate::pyfmt::repr(x)
}

/// Stable non-cryptographic hash of a contig name, used only to make temp
/// pileup filenames unique across contigs that sanitize to the same string.
fn name_hash(s: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.hash(&mut h);
    h.finish()
}

fn sanitize(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

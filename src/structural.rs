//! Structural (large) assembly-error detection — the largest, most involved
//! stage. Finds big (≥ 50 bp) disagreements between assembly and reads:
//! expansions, collapses, inversions, and haplotype switches.
//!
//! ## Pipeline
//!   1. `detect`   — scan the BAM, extract SV *signals* from each read's CIGAR
//!      (long insertions/deletions) and from split-read geometry (one read
//!      mapping in pieces) → `read_to_contig_<chrom>.debreak.temp`.
//!   2. `cluster`  — group signals into candidate events by position + size.
//!   3. `genotype` — add genotype + flanking coverage from the BAM.
//!   4. `filterae` — pair expansions/collapses (haplotype switches), filter by
//!      support/coverage, write `structural_error.bed` + the summary block.
//!
//! Output is kept byte-identical to the Python tool so it can be diffed directly.
//!
//! ## Systems background: how a read encodes an SV
//! Each aligned read carries a **CIGAR** string — a run-length encoding of how
//! it lines up with the reference: `M` match, `I` insertion (bases in the read,
//! not the contig), `D` deletion (bases in the contig, not the read), `S`/`H`
//! soft/hard clip (unaligned read ends), etc. A long `I`/`D` op *is* a candidate
//! structural error. When one read spans a breakpoint it may map as two separate
//! **split** alignments (linked by an `SA` tag); the geometry between those
//! pieces is the other SV signal source. We reduce each raw record to the small
//! [`Aln`] struct holding just these fields.

use std::collections::HashMap;
use std::fs;
use std::io::{BufWriter, Write};
use std::path::Path;

use rayon::prelude::*;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record::data::field::{Tag, Value};

use crate::contig::ContigInfo;

/// One alignment record reduced to the fields the SV logic needs.
///
/// `#[derive(Clone)]` asks the compiler to generate a `.clone()` that deep-copies
/// every field. We need it because the clustering step groups and re-visits the
/// same alignments; an `Aln` is small and cloned rarely, so this is fine. Fields
/// are owned (`String`, `Vec`) so an `Aln` outlives the BAM reader it came from.
#[derive(Clone)]
struct Aln {
    name: String,
    flag: u16,
    chrom: String,
    pos: i64,       // reference start, 1-based (pysam reference_start+1)
    refend: i64,    // pos + reference-consumed length
    clip: [i64; 3], // [leftclip, query_alignment_length, rightclip]
    mapq: i64,
    cigar: Vec<(char, i64)>,
    sa: Option<String>,
    secondary: bool,
    supplementary: bool,
}

/// An SV signal line, columns: chrom pos size type readname flag mapq.
///
/// A `type` alias gives a meaningful name to an existing type without creating a
/// new one — `Signal` and `String` are interchangeable. It's pure documentation:
/// a function returning `Vec<Signal>` reads far better than `Vec<String>`, at
/// zero runtime cost.
type Signal = String;

/// Parse one BAM record into the reduced `Aln`, or `None` if it should be
/// skipped (unmapped / unparseable). Equivalent to the per-record work the
/// original did inside its pysam fetch() loop.
fn record_to_aln(record: &bam::Record, header: &noodles_sam::Header) -> Option<Aln> {
    let flags = record.flags();
    if flags.is_unmapped() {
        return None;
    }
    let ref_id = match record.reference_sequence_id() {
        Some(Ok(id)) => id,
        _ => return None,
    };
    let chrom = match header.reference_sequences().get_index(ref_id) {
        Some((name, _)) => String::from_utf8_lossy(name.as_ref()).into_owned(),
        None => return None,
    };
    let pos = match record.alignment_start() {
        Some(Ok(p)) => usize::from(p) as i64,
        _ => return None,
    };

    // CIGAR -> owned (char,len), plus clips, aligned query length, ref span.
    let mut cigar: Vec<(char, i64)> = Vec::new();
    for op in record.cigar().iter() {
        let op = match op {
            Ok(o) => o,
            Err(_) => return None,
        };
        let ch = match op.kind() {
            Kind::Match => 'M',
            Kind::Insertion => 'I',
            Kind::Deletion => 'D',
            Kind::Skip => 'N',
            Kind::SoftClip => 'S',
            Kind::HardClip => 'H',
            Kind::Pad => 'P',
            Kind::SequenceMatch => '=',
            Kind::SequenceMismatch => 'X',
        };
        cigar.push((ch, op.len() as i64));
    }

    let leftclip = match cigar.first() {
        Some((c, n)) if *c == 'S' || *c == 'H' => *n,
        _ => 0,
    };
    let rightclip = match cigar.last() {
        Some((c, n)) if *c == 'S' || *c == 'H' => *n,
        _ => 0,
    };
    // query_alignment_length = query bases consumed by the alignment (M,I,=,X).
    let qalen: i64 = cigar
        .iter()
        .filter(|(c, _)| matches!(c, 'M' | 'I' | '=' | 'X'))
        .map(|(_, n)| *n)
        .sum();
    // reference span (M,D,N,=,X) gives reference_end.
    let reflen: i64 = cigar
        .iter()
        .filter(|(c, _)| matches!(c, 'M' | 'D' | 'N' | '=' | 'X'))
        .map(|(_, n)| *n)
        .sum();

    let mapq = record
        .mapping_quality()
        .map(|q| q.get() as i64)
        .unwrap_or(255);
    let sa = match record.data().get(&Tag::OTHER_ALIGNMENTS) {
        Some(Ok(Value::String(s))) => Some(String::from_utf8_lossy(s.as_ref()).into_owned()),
        _ => None,
    };

    Some(Aln {
        name: String::from_utf8_lossy(record.name().map(|n| n.as_ref()).unwrap_or(b""))
            .into_owned(),
        flag: flags.bits(),
        chrom,
        pos,
        refend: pos + reflen,
        clip: [leftclip, qalen, rightclip],
        mapq,
        cigar,
        sa,
        secondary: flags.is_secondary(),
        supplementary: flags.is_supplementary(),
    })
}

/// The concrete indexed BAM reader produced by `build_from_path`. Exposed at
/// `pub(crate)` so `correct::structural` can reuse the same open+query
/// pattern for its per-error read fetch instead of duplicating it.
pub(crate) type IdxReader = bam::io::IndexedReader<bgzf::io::Reader<std::fs::File>>;

/// Open an indexed BAM and read its header, ready for `query()`. Same open
/// sequence used by `detect()`/`genotype()`'s `map_init` closures.
pub(crate) fn open_indexed(bam_path: &Path) -> std::io::Result<(IdxReader, noodles_sam::Header)> {
    let mut reader = bam::io::indexed_reader::Builder::default().build_from_path(bam_path)?;
    let header = reader.read_header()?;
    Ok((reader, header))
}

/// Fetch every alignment overlapping a whole contig, in coordinate order
/// (== pysam `fetch(chrom)`). Only this contig's records are held in memory,
/// so peak RSS is bounded by the single largest contig rather than the whole
/// BAM. Returns the records for one chromosome.
fn query_chrom(
    reader: &mut IdxReader,
    header: &noodles_sam::Header,
    chrom: &str,
    clen: i64,
) -> std::io::Result<Vec<Aln>> {
    let start = Position::try_from(1).unwrap();
    let end = Position::try_from(clen.max(1) as usize).unwrap();
    let region = Region::new(chrom, start..=end);
    let mut out = Vec::new();
    for result in reader.query(header, &region)?.records() {
        let record = result?;
        if let Some(a) = record_to_aln(&record, header) {
            out.push(a);
        }
    }
    Ok(out)
}

/// Fetch a contig's qualifying alignments once and return their 1-based inclusive
/// reference intervals as two ASCENDING-sorted arrays (starts `rs`, ends `re`).
/// Qualifying == pysam `count(..., read_callback='all')`: exclude
/// UNMAP(0x4)|SECONDARY(0x100)|QCFAIL(0x200)|DUP(0x400), include supplementary —
/// the exact record set count_region used to count per window.
fn chrom_cov_intervals(
    reader: &mut IdxReader,
    header: &noodles_sam::Header,
    chrom: &str,
) -> std::io::Result<(Vec<i64>, Vec<i64>)> {
    let clen = header
        .reference_sequences()
        .get(chrom.as_bytes())
        .map(|m| usize::from(m.length()) as i64)
        .unwrap_or(0);
    let mut starts = Vec::new();
    let mut ends = Vec::new();
    if clen < 1 {
        return Ok((starts, ends)); // contig absent from BAM header -> no coverage
    }
    let region = Region::new(
        chrom,
        Position::try_from(1).unwrap()..=Position::try_from(clen as usize).unwrap(),
    );
    for result in reader.query(header, &region)?.records() {
        let record = result?;
        let bits = record.flags().bits();
        if bits & (0x4 | 0x100 | 0x200 | 0x400) != 0 {
            continue;
        }
        let pos = match record.alignment_start() {
            Some(Ok(p)) => usize::from(p) as i64,
            _ => continue,
        };
        // reference span (M,D,N,=,X) -> 1-based inclusive end = pos + reflen - 1.
        let reflen: i64 = record
            .cigar()
            .iter()
            .filter_map(|op| op.ok())
            .filter(|op| {
                matches!(
                    op.kind(),
                    Kind::Match
                        | Kind::Deletion
                        | Kind::Skip
                        | Kind::SequenceMatch
                        | Kind::SequenceMismatch
                )
            })
            .map(|op| op.len() as i64)
            .sum();
        starts.push(pos);
        ends.push(pos + reflen - 1);
    }
    starts.sort_unstable();
    ends.sort_unstable();
    Ok((starts, ends))
}

/// Count alignments overlapping the 0-based half-open window [start,end) using the
/// pre-sorted interval arrays from `chrom_cov_intervals`. Identical semantics to
/// the old count_region: window -> noodles region [start+1, end] 1-based inclusive;
/// a record [rs,re] intersects iff rs <= e AND re >= s, so the count over sorted
/// arrays is #{rs <= e} - #{re < s}.
fn count_window(starts: &[i64], ends: &[i64], start: i64, end: i64) -> i64 {
    if end <= start || end < 1 {
        return 0;
    }
    let s = (start + 1).max(1);
    let e = end.max(1);
    let le = starts.partition_point(|&rs| rs <= e); // #{rs <= e}
    let lt = ends.partition_point(|&re| re < s); // #{re < s}
    (le - lt) as i64
}

type DelInsPairList = (Vec<(i64, i64)>, Vec<(i64, i64)>);

/// Extract INS/DEL signals from a single CIGAR string, with the same within-read
/// merging the Python `cigardeletion()` performs. Returns (deletions, insertions)
/// as (position, size) pairs. `min_size`/`max_size` gate which gaps are recorded.
fn cigardeletion(pos: i64, cigar: &[(char, i64)], min_size: i64, max_size: i64) -> DelInsPairList {
    let mut reflen = 0i64;
    let mut readlen = 0i64;
    let mut deletions: Vec<(i64, i64)> = Vec::new();
    let mut insertions: Vec<(i64, i64)> = Vec::new();

    for &(c, num) in cigar {
        match c {
            'M' | 'N' | 'P' | '=' | 'X' => {
                readlen += num;
                reflen += num;
            }
            'I' => {
                if num >= min_size && num <= max_size {
                    insertions.push((pos + reflen, num));
                }
                readlen += num;
            }
            'D' => {
                if num >= min_size && num <= max_size {
                    deletions.push((pos + reflen, num));
                }
                reflen += num;
            }
            'S' | 'H' => { /* clips: tracked by caller */ }
            _ => {}
        }
    }
    let _ = readlen;

    // Merge deletions whose inter-gap <= 500 (restart scan after each merge).
    loop {
        if deletions.len() == 1 {
            break;
        }
        let mut merged = false;
        let mut i = deletions.len().saturating_sub(1);
        while i > 0 {
            let gap = deletions[i].0 - deletions[i - 1].0 - deletions[i - 1].1;
            if gap <= 500 {
                let newsize = deletions[i - 1].1 + deletions[i].1;
                let newpos = deletions[i - 1].0;
                deletions.remove(i);
                deletions[i - 1] = (newpos, newsize);
                merged = true;
                break;
            } else {
                i -= 1;
            }
        }
        if !merged {
            break;
        }
    }

    // Merge insertions; window depends on the larger size. Note the Python quirk:
    // when max(l1,l2) < 100 the window ends up 600 (not 200) due to the second
    // reassignment, so window is 400 only for 100 <= max < 500, else 600.
    loop {
        if insertions.len() == 1 {
            break;
        }
        let mut merged = false;
        let mut i = insertions.len().saturating_sub(1);
        while i > 0 {
            let l1 = insertions[i].1;
            let l2 = insertions[i - 1].1;
            let gap = insertions[i].0 - insertions[i - 1].0;
            let maxl = l1.max(l2);
            let window = if (100..500).contains(&maxl) { 400 } else { 600 };
            if gap > window {
                if i == 1 {
                    break;
                }
                i -= 1;
            } else {
                let newpos = insertions[i - 1].0;
                let newsize = l1 + l2;
                insertions.remove(i);
                insertions[i - 1] = (newpos, newsize);
                merged = true;
                break;
            }
        }
        if !merged {
            break;
        }
    }

    (deletions, insertions)
}

/// Split-read SV detection. Port of `segmentdeletion(..., if_contig=False)`.
fn segmentdeletion(segments: &[Aln], min_size: i64, max_size: i64) -> Vec<Signal> {
    // Need at least one primary segment (flag <= 16).
    if !segments.iter().any(|c| c.flag <= 16) {
        return Vec::new();
    }
    // Keep segments whose aligned length is a meaningful fraction of the read.
    let segs: Vec<&Aln> = segments
        .iter()
        .filter(|c| {
            let total = c.clip[0] + c.clip[1] + c.clip[2];
            c.clip[1] as f64 >= (0.05 * total as f64).min(20000.0)
        })
        .collect();
    if segs.len() <= 1 {
        return Vec::new();
    }

    let mut sv: Vec<Signal> = Vec::new();
    for iii in 0..segs.len() - 1 {
        let primary = segs[iii];
        let chrom = &primary.chrom;
        let priflag = (primary.flag % 32) > 15;
        let mut samedirchr: Vec<&Aln> = Vec::new();
        let mut samechr: Vec<&Aln> = Vec::new();
        for c in &segs[iii + 1..] {
            if c.clip[1] < 300 {
                continue;
            }
            let f = (c.flag % 32) > 15;
            if c.chrom != *chrom {
                // diffchr: unused in non-ref mode
            } else if f != priflag {
                samechr.push(c);
            } else {
                samedirchr.push(c);
            }
        }

        // Same-orientation segments -> insertions / deletions.
        for c in &samedirchr {
            let (leftread, rightread) = if c.pos > primary.pos && c.refend - primary.refend > -200 {
                (primary, *c)
            } else if c.pos < primary.pos && primary.refend - c.refend > -200 {
                (*c, primary)
            } else {
                continue;
            };
            let leftinfo = leftread.clip;
            let rightinfo = rightread.clip;

            // insertion
            let window = 300;
            if (rightread.pos - leftread.refend).abs() <= window {
                let overlap = rightread.pos - leftread.refend;
                let ins_size = rightinfo[0] - leftinfo[1] - leftinfo[0] - overlap;
                if min_size <= ins_size && ins_size <= max_size {
                    let p = rightread.pos.min(leftread.refend);
                    let avgq = (c.mapq + primary.mapq) / 2;
                    sv.push(format!(
                        "{}\t{}\t{}\tI-segment\t{}\t{}\t{}",
                        chrom,
                        p,
                        ins_size,
                        primary.name,
                        c.flag as i64 + primary.flag as i64,
                        avgq
                    ));
                }
            }
            // deletion
            let overlapmap = leftinfo[0] + leftinfo[1] - rightinfo[0];
            if -200 < overlapmap && overlapmap < 2000 {
                let del_size = rightread.pos - leftread.refend + overlapmap;
                if min_size <= del_size && del_size <= max_size {
                    let p = leftread.refend - overlapmap.max(0);
                    let avgq = (c.mapq + primary.mapq) / 2;
                    sv.push(format!(
                        "{}\t{}\t{}\tD-segment\t{}\t{}\t{}",
                        chrom, p, del_size, primary.name, c.flag, avgq
                    ));
                }
            }
        }

        // Opposite-orientation segments -> inversions.
        for c in &samechr {
            let (leftread, rightread) = if c.pos > primary.pos && c.refend - primary.refend > -200 {
                (primary, *c)
            } else if c.pos < primary.pos && primary.refend - c.refend > -200 {
                (*c, primary)
            } else {
                continue;
            };
            let leftinfo = leftread.clip;
            let rightinfo = rightread.clip;
            let avgq = (c.mapq + primary.mapq) / 2;

            let overlapmap = rightinfo[0] + rightinfo[1] - leftinfo[2];
            if -200 < overlapmap
                && overlapmap < 500
                && (rightread.refend - leftread.refend) >= 100.max(overlapmap)
            {
                let inv_size = rightread.refend - leftread.refend - overlapmap;
                if min_size <= inv_size && inv_size <= max_size {
                    sv.push(format!(
                        "{}\t{}\t{}\tINV-segment\t{}\t{}\t{}",
                        chrom, leftread.refend, inv_size, primary.name, c.flag, avgq
                    ));
                    continue;
                }
            }
            let overlapmap = rightinfo[1] + rightinfo[2] - leftinfo[0];
            if -200 < overlapmap
                && overlapmap < 500
                && (rightread.pos - leftread.pos) >= 100.max(overlapmap)
            {
                let inv_size = rightread.pos - leftread.pos - overlapmap;
                if min_size <= inv_size && inv_size <= max_size {
                    sv.push(format!(
                        "{}\t{}\t{}\tINV-segment\t{}\t{}\t{}",
                        chrom, leftread.pos, inv_size, primary.name, c.flag, avgq
                    ));
                    continue;
                }
            }
        }
    }
    sv
}

/// Run signal detection for one large contig, writing its debreak.temp file and
/// returning all signal lines.
fn detect_signals(
    outpath: &Path,
    alns: &[Aln],
    chrom: &str,
    min_size: i64,
    max_size: i64,
) -> std::io::Result<Vec<Signal>> {
    let mut signals: Vec<Signal> = Vec::new();
    // Preserve insertion order of split-read groups (Python dict order).
    let mut order: Vec<String> = Vec::new();
    let mut groups: HashMap<String, Vec<Aln>> = HashMap::new();

    for a in alns {
        if a.secondary {
            continue;
        }
        if a.supplementary {
            let (dels, inss) = cigardeletion(a.pos, &a.cigar, 5, max_size);
            push_cigar_signals(&mut signals, chrom, &dels, "D-cigar", &inss, a, min_size);
            // Group with primary if same chrom.
            if let Some(sa) = &a.sa {
                let pri_chrom = sa.split(',').next().unwrap_or("");
                if pri_chrom == chrom {
                    add_group(&mut order, &mut groups, a);
                }
            }
        } else {
            let (dels, inss) = cigardeletion(a.pos, &a.cigar, 5, max_size);
            push_cigar_signals(&mut signals, chrom, &dels, "D-cigar", &inss, a, min_size);
            if let Some(sa) = &a.sa {
                // SA is ";"-separated, last element empty; first field of each is chrom.
                let chroms: Vec<&str> = sa
                    .split(';')
                    .filter(|s| !s.is_empty())
                    .map(|s| s.split(',').next().unwrap_or(""))
                    .collect();
                if chroms.contains(&chrom) {
                    add_group(&mut order, &mut groups, a);
                }
            }
        }
    }

    for name in &order {
        let g = &groups[name];
        if g.len() < 2 || g.len() > 20 {
            continue;
        }
        for line in segmentdeletion(g, min_size, max_size) {
            signals.push(line);
        }
    }

    // Persist to match the Python intermediate file.
    let ws = outpath.join("debreak_workspace");
    fs::create_dir_all(&ws)?;
    let mut f = BufWriter::new(fs::File::create(
        ws.join(format!("read_to_contig_{}.debreak.temp", chrom)),
    )?);
    for s in &signals {
        writeln!(f, "{}", s)?;
    }
    f.flush()?;
    Ok(signals)
}

fn add_group(order: &mut Vec<String>, groups: &mut HashMap<String, Vec<Aln>>, a: &Aln) {
    if !groups.contains_key(&a.name) {
        order.push(a.name.clone());
    }
    groups.entry(a.name.clone()).or_default().push(a.clone());
}

/// Write CIGAR-derived signals (deletions then insertions), filtered to >= min_size.
fn push_cigar_signals(
    out: &mut Vec<Signal>,
    chrom: &str,
    dels: &[(i64, i64)],
    _dtype: &str,
    inss: &[(i64, i64)],
    a: &Aln,
    min_size: i64,
) {
    for &(p, s) in dels {
        if s >= min_size {
            out.push(format!(
                "{}\t{}\t{}\tD-cigar\t{}\t{}\t{}",
                chrom, p, s, a.name, a.flag, a.mapq
            ));
        }
    }
    for &(p, s) in inss {
        if s >= min_size {
            out.push(format!(
                "{}\t{}\t{}\tI-cigar\t{}\t{}\t{}",
                chrom, p, s, a.name, a.flag, a.mapq
            ));
        }
    }
}

// ----- helpers operating on signal/merged lines (tab-joined, like Python) -----

fn field(s: &str, i: usize) -> &str {
    s.split('\t').nth(i).unwrap_or("")
}
fn fi(s: &str, i: usize) -> i64 {
    field(s, i).parse().unwrap_or(0)
}
fn ff(s: &str, i: usize) -> f64 {
    field(s, i).parse().unwrap_or(0.0)
}

/// Merge a group of same-event SV signals by size. Port of mergeinfo_insertion.
fn mergeinfo(mut candi: Vec<String>, min_support: i64) -> Vec<String> {
    candi.sort_by_key(|c| fi(c, 2));
    if candi.len() as f64 >= 1.5 * min_support as f64 {
        let upper = fi(&candi[candi.len() * 3 / 4], 2);
        let lower = fi(&candi[candi.len() / 4], 2);
        if upper as f64 > 1.75 * lower as f64 && upper - lower > 50 {
            let g = assign(&candi, upper, lower);
            let g = assign(
                &g.0.iter().chain(g.1.iter()).cloned().collect::<Vec<_>>(),
                g.2,
                g.3,
            );
            // Python calls assign three times, threading the recomputed means.
            let g = assign(
                &g.0.iter().chain(g.1.iter()).cloned().collect::<Vec<_>>(),
                g.2,
                g.3,
            );
            let mut merged: Vec<String> = Vec::new();
            if g.0.len() as i64 >= min_support {
                merged.extend(oneevent(g.0.clone(), min_support));
            }
            if g.1.len() as i64 >= min_support {
                merged.extend(oneevent(g.1.clone(), min_support));
            }
            if merged.len() == 2 {
                return merged.into_iter().map(|m| m + "\tCompoundSV").collect();
            }
            if merged.len() == 1 {
                return vec![merged.into_iter().next().unwrap() + "\tUnique"];
            }
            return merged;
        }
    }
    let merged = oneevent(candi, min_support);
    if merged.len() == 1 {
        vec![merged.into_iter().next().unwrap() + "\tUnique"]
    } else {
        Vec::new()
    }
}

/// Split candidates between two size means, then recompute the means.
fn assign(candi: &[String], mean1: i64, mean2: i64) -> (Vec<String>, Vec<String>, i64, i64) {
    let mut g1 = Vec::new();
    let mut g2 = Vec::new();
    for c in candi {
        let sz = fi(c, 2);
        if (sz - mean1).abs() <= (mean2 - sz).abs() {
            g1.push(c.clone());
        } else {
            g2.push(c.clone());
        }
    }
    let m1 = if g1.is_empty() {
        mean1
    } else {
        g1.iter().map(|c| fi(c, 2)).sum::<i64>() / g1.len() as i64
    };
    let m2 = if g2.is_empty() {
        mean2
    } else {
        g2.iter().map(|c| fi(c, 2)).sum::<i64>() / g2.len() as i64
    };
    (g1, g2, m1, m2)
}

/// Collapse one cluster of signals into a single merged event. Port of
/// mergeinfo_insertion_oneevent.
fn oneevent(mut candi: Vec<String>, min_support: i64) -> Vec<String> {
    candi.sort_by_key(|c| fi(c, 2));
    let min_support = min_support.max(2);
    // Trim size outliers from either end.
    while candi.len() as i64 > 2.max(min_support - 2) {
        let last = fi(&candi[candi.len() - 1], 2);
        let mid = fi(&candi[candi.len() / 2], 2);
        let first = fi(&candi[0], 2);
        if last > 2 * mid && last - mid > 30 {
            candi.pop();
            continue;
        }
        if mid > 2 * first && mid - first > 30 {
            candi.remove(0);
            continue;
        }
        break;
    }
    if candi.len() as i64 >= 2.max(min_support) {
        let chrom = field(&candi[0], 0).to_string();
        let n = candi.len() as i64;
        let position: i64 = candi.iter().map(|c| fi(c, 1)).sum::<i64>() / n;
        let length: i64 = candi.iter().map(|c| fi(c, 2)).sum::<i64>() / n;
        let quality: f64 = candi.iter().map(|c| ff(c, 6)).sum::<f64>() / n as f64;
        let mut readnames = String::new();
        for c in &candi {
            readnames.push_str(field(c, 4));
            readnames.push(';');
        }
        readnames.pop(); // drop trailing ';'
        let numread = readnames.split(';').count();
        vec![format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t\t{}",
            chrom,
            position,
            length,
            candi.len(),
            numread,
            crate::pyfmt::repr(quality),
            readnames
        )]
    } else {
        Vec::new()
    }
}

/// Window-cluster the "large" signals (>2000 bp) by position. Shared by DEL/INS/INV.
fn cluster_large(largesv: &mut [String], mins: i64) -> Vec<String> {
    largesv.sort_by_key(|a| (fi(a, 1), fi(a, 2)));
    let mut out: Vec<String> = Vec::new();
    let mut start = 0i64;
    let mut candi: Vec<String> = Vec::new();
    for ev in largesv.iter() {
        if fi(ev, 1) <= start + 1600 {
            candi.push(ev.clone());
            continue;
        }
        if candi.len() as i64 >= mins {
            out.extend(mergeinfo(std::mem::take(&mut candi), mins));
        }
        candi = vec![ev.clone()];
        start = fi(ev, 1);
    }
    if candi.len() as i64 >= mins {
        out.extend(mergeinfo(candi, mins));
    }
    out
}

/// Peak-find dense signal regions over a per-base coverage track. Port of the
/// genomeposition scan shared by cluster()/cluster_ins().
fn find_regions(positions: &[i32], maxdepth: f64) -> Vec<(i64, i64, i64)> {
    let mut regions: Vec<(i64, i64, i64)> = Vec::new();
    let mut inblock = false;
    let threshold = 3i32;
    let mut start = 0i64;
    let mut maxdep = 0i32;
    let mut localdep: Vec<i32> = Vec::new();
    for (i, &v) in positions.iter().enumerate() {
        if inblock {
            if v as f64 >= (maxdep as f64 / 10.0).max(threshold as f64) {
                localdep.push(v);
                if v > maxdep {
                    maxdep = v;
                }
            } else {
                inblock = false;
                let end = i as i64;
                if maxdep as f64 <= maxdepth {
                    let peakpos = localdep.iter().position(|&x| x == maxdep).unwrap();
                    let mut peakleft = 0i64;
                    for k in 0..peakpos {
                        if localdep[peakpos - k - 1] as f64 >= maxdep as f64 / 10.0 {
                            peakleft += 1;
                        } else {
                            break;
                        }
                    }
                    regions.push((start + peakpos as i64 - peakleft, end, maxdep as i64));
                }
                maxdep = 0;
                localdep.clear();
            }
        } else if v > threshold {
            inblock = true;
            localdep = vec![v];
            start = i as i64;
            maxdep = v;
        }
    }
    regions
        .into_iter()
        .filter(|r| (r.2 as f64) < maxdepth)
        .collect()
}

/// Cluster deletion signals into merged events. Port of cluster().
fn cluster_del(signals: &[String], contiglen: usize, mins: i64, maxdepth: f64) -> Vec<String> {
    let mut largesv: Vec<String> = signals
        .iter()
        .filter(|c| c.contains("D-") && fi(c, 2) > 2000)
        .cloned()
        .collect();
    let largedel = cluster_large(&mut largesv, mins);

    let small: Vec<String> = signals
        .iter()
        .filter(|c| c.contains("D-") && fi(c, 2) <= 3000)
        .cloned()
        .collect();
    let mut genome = vec![0i32; contiglen];
    for c in &small {
        let s = fi(c, 1);
        let e = s + fi(c, 2);
        // Python slices [start-1:end-1] (inclusive of start-1, exclusive of end-1).
        let lo = (s - 1).max(0) as usize;
        let hi = ((e - 1).max(0) as usize).min(contiglen);
        for g in genome.iter_mut().take(hi).skip(lo) {
            *g += 1;
        }
    }
    let regions = find_regions(&genome, maxdepth);

    let mut sv: Vec<String> = Vec::new();
    for d in &regions {
        let info: Vec<String> = small
            .iter()
            .filter(|c| {
                let s = fi(c, 1);
                let e = s + fi(c, 2);
                e.min(d.1) - d.0.max(s) > 0
            })
            .cloned()
            .collect();
        sv.extend(mergeinfo(info, mins));
    }

    let mut newsv: Vec<String> = Vec::new();
    for c in &largedel {
        let mut overlaps = false;
        for d in &sv {
            let cl = fi(c, 1) + fi(c, 2);
            let dl = fi(d, 1) + fi(d, 2);
            if cl.min(dl) - fi(c, 1).max(fi(d, 1)) > 0
                && 0.8 * fi(d, 2) as f64 <= fi(c, 2) as f64
                && (fi(c, 2) as f64) <= fi(d, 2) as f64 / 0.8
            {
                overlaps = true;
                break;
            }
        }
        if !overlaps {
            newsv.push(c.clone());
        }
    }
    newsv.extend(sv);
    newsv.sort_by_key(|a| (fi(a, 1), fi(a, 2)));
    newsv
}

/// Cluster insertion or inversion signals. Port of cluster_ins().
fn cluster_ins(
    signals: &[String],
    chrom: &str,
    contiglen: usize,
    mins: i64,
    maxdepth: f64,
    svtype: &str,
) -> Vec<String> {
    let tag = if svtype == "ins" { "I-" } else { "INV-" };
    let mut largesv: Vec<String> = signals
        .iter()
        .filter(|c| c.contains(tag) && fi(c, 2) > 2000)
        .cloned()
        .collect();
    let largedel = cluster_large(&mut largesv, mins);

    let small: Vec<String> = signals
        .iter()
        .filter(|c| c.contains(tag) && fi(c, 2) <= 3000)
        .cloned()
        .collect();
    let mut genome = vec![0i32; contiglen];
    for c in &small {
        let s = fi(c, 1) - 100;
        let e = fi(c, 1) + 100;
        let lo = (s - 1).max(0) as usize;
        let hi = ((e - 1).max(0) as usize).min(contiglen);
        for g in genome.iter_mut().take(hi).skip(lo) {
            *g += 1;
        }
    }
    let regions = find_regions(&genome, maxdepth);

    let mut sv: Vec<String> = Vec::new();
    for d in &regions {
        let info: Vec<String> = small
            .iter()
            .filter(|c| {
                let s = fi(c, 1) - 50;
                let e = s + 100;
                e.min(d.1) - d.0.max(s) > 0
            })
            .cloned()
            .collect();
        for m in mergeinfo(info, mins) {
            sv.push(format!("{}\t{}\t{}\t{}\t{}", m, chrom, d.0, d.1, d.2));
        }
    }

    let mut newsv: Vec<String> = Vec::new();
    for c in &largedel {
        let mut overlaps = false;
        for d in &sv {
            let cl = fi(c, 1) + fi(c, 2);
            let dl = fi(d, 1) + fi(d, 2);
            if cl.min(dl) - fi(c, 1).max(fi(d, 1)) > 0
                && 0.8 * fi(d, 2) as f64 <= fi(c, 2) as f64
                && (fi(c, 2) as f64) <= fi(d, 2) as f64 / 0.8
            {
                overlaps = true;
                break;
            }
        }
        if !overlaps {
            newsv.push(c.clone());
        }
    }
    newsv.extend(sv);
    newsv.sort_by_key(|a| (fi(a, 1), fi(a, 2)));
    newsv
}

/// Build assembly_errors lines from merged DEL/INS/INV events. Port of
/// assembly_info_cluster().
fn assembly_info(
    del: &[String],
    ins: &[String],
    inv: &[String],
    min_size: i64,
    max_size: i64,
) -> Vec<String> {
    let mut out = Vec::new();
    for c in del {
        let sz = fi(c, 2);
        if min_size <= sz && sz <= max_size {
            out.push(format!(
                "{}\t{}\t{}\t{}\tExpansion\tSize={}\t{}",
                field(c, 0),
                field(c, 1),
                fi(c, 1) + sz,
                field(c, 3),
                sz,
                field(c, 7)
            ));
        }
    }
    for c in ins {
        let sz = fi(c, 2);
        if min_size <= sz && sz <= max_size {
            out.push(format!(
                "{}\t{}\t{}\t{}\tCollapse\tSize={}\t{}",
                field(c, 0),
                field(c, 1),
                fi(c, 1) + 1,
                field(c, 3),
                sz,
                field(c, 7)
            ));
        }
    }
    for c in inv {
        let sz = fi(c, 2);
        if min_size <= sz && sz <= max_size {
            out.push(format!(
                "{}\t{}\t{}\t{}\tInversion\t{}",
                field(c, 0),
                field(c, 1),
                fi(c, 1) + sz,
                field(c, 3),
                field(c, 7)
            ));
        }
    }
    out
}

/// Add genotype + flanking coverage to each assembly-error line. Port of
/// genotype(): coverage is counted per-contig from the BAM index (matching the
/// original's `samfile.count(chrom, ...)`, which is chromosome-specific).
///
/// This is the hot path of the structural stage: it issues two BAM index queries
/// (flanking coverage) per assembly-error candidate, and there can be thousands
/// of candidates. The queries are independent, so they run in parallel with one
/// IndexedReader per rayon worker (`map_init`). Order is preserved by the indexed
/// par_iter + collect, and `start < 0` candidates are dropped exactly as before
/// (mapped to `None`, then flattened), so the output is byte-identical.
fn genotype(bam_path: &Path, ae: &[String]) -> std::io::Result<Vec<String>> {
    // Group candidate indices by contig. The old code issued 2 tiny BAM index
    // queries (flanking coverage) PER candidate — ~2*len(ae) random index seeks,
    // the dominant cost of the structural stage. Instead we fetch each contig's
    // qualifying alignments ONCE, build sorted start/end arrays, and answer every
    // flank window for that contig with two binary searches. This is exactly the
    // pysam `count(..., read_callback='all')` set count_region computed: a record
    // whose 1-based inclusive ref interval [rs,re] intersects the query interval
    // [s,e] iff rs <= e AND re >= s. Over sorted arrays that count is
    // #{rs <= e} - #{re < s}, byte-identical to the per-window index queries.
    let mut by_chrom: std::collections::HashMap<&str, Vec<usize>> =
        std::collections::HashMap::new();
    for (i, c) in ae.iter().enumerate() {
        by_chrom.entry(field(c, 0)).or_default().push(i);
    }
    let chroms: Vec<&str> = by_chrom.keys().copied().collect();

    // Parallel over contigs; one IndexedReader per rayon worker (reused across the
    // contigs it handles), matching the structural loop's memory profile.
    //
    // `map_init(init, |state, item| ...)` is rayon's answer to "I need an
    // expensive per-thread resource." `init` runs ONCE per worker thread and its
    // result (`state`) is handed mutably to every item that worker processes.
    // Opening a BAM reader is costly, and readers aren't `Sync`, so we give each
    // worker its own instead of sharing or reopening per candidate — the pattern
    // that turned the old ~44k tiny index seeks into a handful of per-contig ones.
    let per_chrom: Vec<Vec<(usize, Option<String>)>> = chroms
        .par_iter()
        .map_init(
            || {
                let mut r = bam::io::indexed_reader::Builder::default()
                    .build_from_path(bam_path)
                    .expect("open indexed BAM for genotype worker");
                let h = r
                    .read_header()
                    .expect("read BAM header for genotype worker");
                (r, h)
            },
            |(reader, header), chrom| -> std::io::Result<Vec<(usize, Option<String>)>> {
                let (starts, ends) = chrom_cov_intervals(reader, header, chrom)?;
                let idxs = &by_chrom[chrom];
                let mut out = Vec::with_capacity(idxs.len());
                for &i in idxs {
                    let c = &ae[i];
                    let start = fi(c, 1);
                    let stop = fi(c, 2);
                    if start < 0 {
                        out.push((i, None));
                        continue;
                    }
                    let leftcov = count_window(&starts, &ends, (start - 100).max(0), start);
                    let rightcov = count_window(&starts, &ends, stop, stop + 100);
                    let gt = if fi(c, 3) as f64 >= 0.6 * leftcov.min(rightcov) as f64 {
                        "1/1"
                    } else {
                        "1/0"
                    };
                    out.push((
                        i,
                        Some(format!(
                            "{}\t{}\t{}\t{}\t{}",
                            c,
                            gt,
                            leftcov,
                            rightcov,
                            rightcov.min(leftcov)
                        )),
                    ));
                }
                Ok(out)
            },
        )
        .collect::<std::io::Result<Vec<_>>>()?;

    // Scatter back into ae order so the flattened output is byte-identical.
    let mut slots: Vec<Option<String>> = vec![None; ae.len()];
    for chunk in per_chrom {
        for (i, v) in chunk {
            slots[i] = v;
        }
    }
    Ok(slots.into_iter().flatten().collect())
}

fn dedup_count(reads: &str) -> usize {
    let mut seen = std::collections::HashSet::new();
    let mut n = 0;
    for r in reads.split(';') {
        if seen.insert(r) {
            n += 1;
        }
    }
    n
}

/// Pair expansions/collapses (haplotype switches), filter, and write outputs.
/// Port of filterae(). Returns total affected bases (for QV).
fn filterae(
    outpath: &Path,
    gt: &[String],
    depth: f64,
    min_size: i64,
    datatype: &str,
) -> std::io::Result<u64> {
    let rat = if datatype == "hifi" { 0.8 } else { 0.7 };
    let highcov = depth * 2.0;
    let lowcov = depth / 2.0;

    let exp: Vec<String> = gt.iter().filter(|c| c.contains("Exp")).cloned().collect();
    let mut col: Vec<String> = gt.iter().filter(|c| c.contains("Col")).cloned().collect();
    let inv: Vec<String> = gt.iter().filter(|c| c.contains("Inv")).cloned().collect();

    let mut new: Vec<String> = Vec::new();
    let mut exponly: Vec<String> = Vec::new();

    for exp_line in &exp {
        let c: Vec<&str> = exp_line.split('\t').collect();
        let mut matched = false;
        let mut remove_idx: Option<usize> = None;
        for (di, d) in col.iter().enumerate() {
            let dcol: Vec<&str> = d.split('\t').collect();
            let cstart: i64 = c[1].parse().unwrap_or(0);
            let cend: i64 = c[2].parse().unwrap_or(0);
            let dstart: i64 = dcol[1].parse().unwrap_or(0);
            let csize: i64 = c[5].split('=').nth(1).unwrap_or("0").parse().unwrap_or(0);
            let dsize: i64 = dcol[5]
                .split('=')
                .nth(1)
                .unwrap_or("0")
                .parse()
                .unwrap_or(0);
            if c[0] == dcol[0]
                && cstart - 250 <= dstart
                && dstart <= 250 + cend
                && csize < 20 * dsize
            {
                matched = true;
                let expread: Vec<&str> = c[6].split(';').collect();
                let goodexp = dedup_count(c[6]);
                let colread: Vec<&str> = dcol[6].split(';').collect();
                let goodcol = dedup_count(dcol[6]);
                let combined = format!("{};{}", c[6], dcol[6]);
                let totaln = dedup_count(&combined);
                let cnt_c: f64 = c[3].parse().unwrap_or(0.0);
                let cnt_d: f64 = dcol[3].parse().unwrap_or(0.0);
                let ratio = cnt_c / cnt_d;
                if (0.33..=3.0).contains(&ratio) {
                    if totaln < (goodexp + goodcol / 2).min(goodcol + goodexp / 2) {
                        if csize > dsize + min_size {
                            new.push(format!(
                                "{}\t{}\t{}\t{}\t{}\tSize={}\t{}\t{}\t{}\t{}\t{}",
                                c[0],
                                c[1],
                                c[2],
                                goodexp,
                                c[4],
                                csize - dsize,
                                c[7],
                                c[8],
                                c[9],
                                c[10],
                                expread.join(";")
                            ));
                        }
                        if csize < dsize - min_size {
                            new.push(format!(
                                "{}\t{}\t{}\t{}\tCollapse\tSize={}\t{}\t{}\t{}\t{}\t{}",
                                c[0],
                                dcol[1],
                                dcol[2],
                                goodcol,
                                dsize - csize,
                                dcol[7],
                                dcol[8],
                                dcol[9],
                                dcol[10],
                                colread.join(";")
                            ));
                        }
                        remove_idx = Some(di);
                        break;
                    } else {
                        new.push(format!(
                            "{}\t{};{}\t{};{}\t{}\tHaplotypeSwitch\tSize={};{}\t-/-\t{}\t{}\t{}\t{}:{}\t{};{}",
                            c[0], c[1], dcol[1], c[2], dcol[2], totaln, cend - cstart, dsize, c[8], c[9], c[10], expread.join(";"), colread.join(";"), goodexp, goodcol
                        ));
                    }
                }
                if 0.33 > ratio {
                    new.push(format!(
                        "{}\t{}\t{}\t{}\tCollapse\tSize={};{}\t-/-\t{}\t{}\t{}\t{}",
                        c[0],
                        dcol[1],
                        dcol[2],
                        goodcol,
                        cend - cstart,
                        dsize,
                        dcol[8],
                        dcol[9],
                        dcol[10],
                        colread.join(";")
                    ));
                }
                if ratio > 3.0 {
                    new.push(format!(
                        "{}\t{}\t{}\t{}\tExpansion\tSize={};{}\t-/-\t{}\t{}\t{}\t{}",
                        c[0],
                        c[1],
                        c[2],
                        goodexp,
                        cend - cstart,
                        dsize,
                        c[8],
                        c[9],
                        c[10],
                        expread.join(";")
                    ));
                }
                remove_idx = Some(di);
                break;
            }
        }
        if let Some(di) = remove_idx {
            col.remove(di);
        }
        if !matched {
            exponly.push(exp_line.clone());
        }
    }

    let mut allsv: Vec<String> = new;
    for c in exponly.iter().chain(col.iter()) {
        let c: Vec<&str> = c.split('\t').collect();
        let goodexp = dedup_count(c[6]);
        let expread: Vec<&str> = c[6].split(';').collect();
        allsv.push(format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c[0],
            c[1],
            c[2],
            goodexp,
            c[4],
            c[5],
            c[7],
            c[8],
            c[9],
            c[10],
            expread.join(";")
        ));
    }
    for c in &inv {
        let c: Vec<&str> = c.split('\t').collect();
        let goodexp = dedup_count(c[5]);
        let expread: Vec<&str> = c[5].split(';').collect();
        let start: i64 = c[1].parse().unwrap_or(0);
        let end: i64 = c[2].parse().unwrap_or(0);
        allsv.push(format!(
            "{}\t{}\t{}\t{}\t{}\tSize={}\t{}\t{}\t{}\t{}\t{}",
            c[0],
            c[1],
            c[2],
            goodexp,
            c[4],
            end - start,
            c[6],
            c[7],
            c[8],
            c[9],
            expread.join(";")
        ));
    }

    // Final support/coverage filter.
    let mut keep: Vec<String> = Vec::new();
    for c in &allsv {
        let maxsize = field(c, 5)
            .split('=')
            .nth(1)
            .unwrap_or("0")
            .split(';')
            .map(|x| x.parse::<i64>().unwrap_or(0))
            .max()
            .unwrap_or(0);
        if maxsize < min_size {
            continue;
        }
        let support = fi(c, 3);
        let mincov = fi(c, 9);
        if support >= 10
            && support as f64 >= rat * mincov as f64
            && lowcov <= mincov as f64
            && (mincov as f64) < highcov
        {
            keep.push(c.clone());
        }
    }

    let mut f = BufWriter::new(fs::File::create(outpath.join("structural_error.bed"))?);
    writeln!(
        f,
        "#Contig_Name\tStart_Position\tEnd_Position\tSupporting_Read\tType\tSize\tHaplotype_Info\tDepth_Left\tDepth_Right\tDepth_Min\tSupporting_Read_Name\tHaplotype_Switch_Info"
    )?;
    for c in &keep {
        writeln!(f, "{}", c)?;
    }
    f.flush()?;

    let nexp = keep.iter().filter(|c| c.contains("Exp")).count();
    let ncol = keep.iter().filter(|c| c.contains("Col")).count();
    let nhet = keep.iter().filter(|c| c.contains("Haplo")).count();
    let ninv = keep.iter().filter(|c| c.contains("Inv")).count();
    let mut s = fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    write!(
        s,
        "Structural error\t{}\nExpansion\t{}\nCollapse\t{}",
        keep.len(),
        nexp,
        ncol
    )?;
    write!(s, "\nHaplotype switch\t{}\nInversion\t{}\n", nhet, ninv)?;

    // Total affected bases (for QV): inversions count 200; others min(size, 10000).
    let mut totalbase: u64 = 0;
    for c in &keep {
        if c.contains("Inv") {
            totalbase += 200;
            continue;
        }
        let minsize = field(c, 5)
            .split('=')
            .nth(1)
            .unwrap_or("0")
            .split(';')
            .map(|x| x.parse::<i64>().unwrap_or(0))
            .chain(std::iter::once(10000))
            .min()
            .unwrap_or(0);
        totalbase += minsize.max(0) as u64;
    }
    Ok(totalbase)
}

/// Entry point: detect structural errors on all large contigs. Writes signal
/// files, structural_error.bed, and the summary block. Returns total affected
/// base count (for QV).
pub fn detect(
    outpath: &Path,
    info: &ContigInfo,
    cov: f64,
    datatype: &str,
    min_size: i64,
    max_size: i64,
) -> std::io::Result<u64> {
    let bam_path = outpath.join("read_to_contig.bam");
    let mins = 1.max((cov / 10.0).round() as i64);
    let maxdepth = cov * 2.0;

    let timing = std::env::var_os("INSPECTOR_CONTIG_TIMING").is_some();
    let per_contig: Vec<(Vec<String>, Vec<String>, Vec<String>)> = info
        .large_contig_len
        .par_iter()
        .map_init(
            || {
                let mut r = bam::io::indexed_reader::Builder::default()
                    .build_from_path(&bam_path)
                    .expect("open indexed BAM for structural worker");
                let h = r
                    .read_header()
                    .expect("read BAM header for structural worker");
                (r, h)
            },
            |(reader, header),
             (chrom, clen)|
             -> std::io::Result<(Vec<String>, Vec<String>, Vec<String>)> {
                let t0 = std::time::Instant::now();
                let chrom_alns = query_chrom(reader, header, chrom, *clen as i64)?;
                let naln = chrom_alns.len();
                let t_read = t0.elapsed().as_secs_f64();
                let signals = detect_signals(outpath, &chrom_alns, chrom, min_size, max_size)?;
                let del = cluster_del(&signals, *clen as usize, mins, maxdepth);
                let ins = cluster_ins(&signals, chrom, *clen as usize, mins, maxdepth, "ins");
                let inv = cluster_ins(&signals, chrom, *clen as usize, mins, maxdepth, "inv");
                if timing {
                    eprintln!(
                        "[contig] {:<28} len={:>10} alns={:>9} read={:>7.2}s total={:>7.2}s",
                        chrom,
                        clen,
                        naln,
                        t_read,
                        t0.elapsed().as_secs_f64()
                    );
                }
                Ok((del, ins, inv))
            },
        )
        .collect::<std::io::Result<Vec<_>>>()?;

    let mut del_all: Vec<String> = Vec::new();
    let mut ins_all: Vec<String> = Vec::new();
    let mut inv_all: Vec<String> = Vec::new();
    for (del, ins, inv) in per_contig {
        del_all.extend(del);
        ins_all.extend(ins);
        inv_all.extend(inv);
    }

    let t_signals = std::time::Instant::now();
    let ae = assembly_info(&del_all, &ins_all, &inv_all, min_size, max_size);
    if timing {
        eprintln!(
            "[stage] contig_signals+cluster {:.2}s ({} AE candidates)",
            t_signals.elapsed().as_secs_f64(),
            ae.len()
        );
    }
    let t_gt = std::time::Instant::now();
    let gt = genotype(&bam_path, &ae)?;
    if timing {
        eprintln!("[stage] genotype {:.2}s", t_gt.elapsed().as_secs_f64());
    }
    let totalbase = filterae(outpath, &gt, cov, min_size, datatype)?;
    Ok(totalbase)
}

//! Reference-based evaluation mode (`--ref`), ported from Inspector's
//! `inspector.py` (`denovo_args.ref`), `denovo_static.py`, `debreak_detect.py`
//! (`detect_sam_ref`), and `debreak_merge.py` (`merge_insertion` /
//! `merge_deletion`).

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::contig::ContigInfo;
use crate::pyfmt;
use crate::tools::{run_shell, shell_quote};

/// Run the full `--ref` pipeline: align contigs to `ref_path`, compute
/// reference coverage & NA50, call contig-vs-ref structural differences, and
/// compute base-pair accuracy on the longest contig.
#[allow(clippy::too_many_arguments)]
pub fn run_reference_eval(
    outpath: &Path,
    ref_path: &Path,
    info: &ContigInfo,
    threads: usize,
    min_size: i64,
    max_size: i64,
    minimap2_bin: &str,
    samtools_bin: &str,
) -> std::io::Result<()> {
    let t_half = (threads / 2).max(1);
    let sam_path = outpath.join("contig_to_ref.sam");
    let bam_path = outpath.join("contig_to_ref.bam");
    let valid_contigs = outpath.join("valid_contig.fa");

    // 1. Align valid contigs to the reference genome (minimap2 -x asm5 --eqx).
    run_shell(&format!(
        "{m} -a -I 10G --eqx -x asm5 -t {t} {r} {c} --secondary=no > {s}",
        m = shell_quote(minimap2_bin),
        t = t_half,
        r = shell_quote(ref_path.to_str().unwrap()),
        c = shell_quote(valid_contigs.to_str().unwrap()),
        s = shell_quote(sam_path.to_str().unwrap()),
    ))?;

    run_shell(&format!(
        "{s} sort -@ {t} {sam} -o {bam}",
        s = shell_quote(samtools_bin),
        t = t_half,
        sam = shell_quote(sam_path.to_str().unwrap()),
        bam = shell_quote(bam_path.to_str().unwrap()),
    ))?;

    run_shell(&format!(
        "{s} index {bam}",
        s = shell_quote(samtools_bin),
        bam = shell_quote(bam_path.to_str().unwrap()),
    ))?;

    // 2. Reference coverage & NA50.
    let ref_chroms = get_ref_align_info(&sam_path, outpath, info.total_length)?;

    // 3. Structural differences (contig vs reference).
    let signals = detect_sam_ref(&sam_path, outpath, min_size, max_size)?;
    merge_and_write_ref_svs(outpath, &ref_chroms, &signals)?;

    // 4. Base-pair accuracy on longest contig.
    basepair_error_ref(&sam_path, outpath, &info.longest_contig)?;

    Ok(())
}

// ---- Step 2: Reference coverage & NA50 (denovo_static.get_ref_align_info) ----

fn parse_cigar_ops(cigar: &str) -> Vec<(char, i64)> {
    let mut ops = Vec::new();
    let mut num = 0i64;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as i64;
        } else {
            ops.push((b as char, num));
            num = 0;
        }
    }
    ops
}

fn get_ref_align_info(
    sam_path: &Path,
    outpath: &Path,
    total_contig_len: u64,
) -> std::io::Result<Vec<String>> {
    let reader = BufReader::new(fs::File::open(sam_path)?);
    let mut ref_chroms: Vec<String> = Vec::new();
    let mut total_ref_base: u64 = 0;
    let mut n50info: Vec<i64> = Vec::new();
    let mut intervals_by_chrom: HashMap<String, Vec<(i64, i64)>> = HashMap::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('@') {
            if line.starts_with("@SQ\t") {
                let mut sn: Option<String> = None;
                let mut ln: Option<u64> = None;
                for tok in line.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse::<u64>().ok();
                    }
                }
                if let (Some(name), Some(len)) = (sn, ln) {
                    ref_chroms.push(name);
                    total_ref_base += len;
                }
            }
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        let flag: u16 = cols[1].parse().unwrap_or(4);
        if flag == 4 || cols[5] == "*" {
            continue;
        }
        let rname = cols[2];
        let pos1: i64 = cols[3].parse().unwrap_or(0);
        let ref_start = pos1 - 1; // 0-based (pysam reference_start)
        let ops = parse_cigar_ops(cols[5]);

        let mut query_aln_len: i64 = 0;
        let mut ref_consumed: i64 = 0;
        for &(op, len) in &ops {
            match op {
                'M' | '=' | 'X' => {
                    query_aln_len += len;
                    ref_consumed += len;
                }
                'I' => query_aln_len += len,
                'D' | 'N' => ref_consumed += len,
                _ => {}
            }
        }
        let ref_end = ref_start + ref_consumed;
        intervals_by_chrom
            .entry(rname.to_string())
            .or_default()
            .push((ref_start, ref_end));

        if matches!(flag, 0 | 2048 | 16 | 2064) {
            n50info.push(query_aln_len);
        }
    }

    n50info.sort_unstable_by(|a, b| b.cmp(a));
    let info_sum: i64 = n50info.iter().sum();
    let mut len_acc = 0i64;
    let mut na50 = 0i64;
    for &c in &n50info {
        len_acc += c;
        if (len_acc as f64) >= 0.5 * (info_sum as f64) {
            na50 = c;
            break;
        }
    }

    let assembly_maplenratio = if total_contig_len > 0 {
        info_sum as f64 / total_contig_len as f64
    } else {
        0.0
    };
    let (base1, base2, base3) = count_ref_coverage(&intervals_by_chrom);
    let base0 = total_ref_base.saturating_sub(base1 + base2 + base3);

    let mut s = fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    write!(s, "\n\n\nReference-based mode:\n")?;
    if total_ref_base > 0 {
        let tr = total_ref_base as f64;
        writeln!(
            s,
            "Genome Coverage /% {}",
            pyfmt::repr((base1 + base2 + base3) as f64 / tr)
        )?;
        writeln!(
            s,
            "Reference base with Depth=0 (including Ns): {};\t{}%",
            base0,
            pyfmt::repr(base0 as f64 / tr * 100.0)
        )?;
        writeln!(
            s,
            "Reference base with Depth=1 {};\t{}%",
            base1,
            pyfmt::repr(base1 as f64 / tr * 100.0)
        )?;
        writeln!(
            s,
            "Reference base with Depth=2 {};\t{}%",
            base2,
            pyfmt::repr(base2 as f64 / tr * 100.0)
        )?;
        writeln!(
            s,
            "Reference base with Depth>2 {};\t{}%",
            base3,
            pyfmt::repr(base3 as f64 / tr * 100.0)
        )?;
    } else {
        writeln!(s, "Genome Coverage /% 0.0")?;
    }
    writeln!(
        s,
        "Assembly contig mapping ratio (length) /%{}",
        pyfmt::repr(assembly_maplenratio)
    )?;
    writeln!(s, "Assembly contig NA50 {}", na50)?;

    Ok(ref_chroms)
}

/// Exact O(N log N) sweep-line equivalent of `denovo_static.count_ref_coverage`.
fn count_ref_coverage(intervals_by_chrom: &HashMap<String, Vec<(i64, i64)>>) -> (u64, u64, u64) {
    let (mut b1, mut b2, mut b3) = (0u64, 0u64, 0u64);
    for spans in intervals_by_chrom.values() {
        let mut events: Vec<(i64, i32)> = Vec::with_capacity(spans.len() * 2);
        for &(start, end) in spans {
            if end > start {
                events.push((start, 1));
                events.push((end, -1));
            }
        }
        events.sort_unstable_by_key(|&(pos, delta)| (pos, delta));
        let mut depth: i64 = 0;
        let mut prev_pos: i64 = 0;
        let mut i = 0;
        while i < events.len() {
            let pos = events[i].0;
            if pos > prev_pos && depth > 0 {
                let len = (pos - prev_pos) as u64;
                match depth {
                    1 => b1 += len,
                    2 => b2 += len,
                    _ => b3 += len,
                }
            }
            while i < events.len() && events[i].0 == pos {
                depth += events[i].1 as i64;
                i += 1;
            }
            prev_pos = pos;
        }
    }
    (b1, b2, b3)
}

// ---- Step 3: detect_sam_ref + debreak_merge + assembly_info_ref ----

struct CigarSv {
    chrom: String,
    pos: i64,
    size: i64,
    kind: &'static str, // "D-cigar" or "I-cigar"
    read_pos: i64,
}

#[derive(Clone)]
struct RefSeg {
    qname: String,
    flag: u16,
    chrom: String,
    pos: i64,
    refend: i64,
    clip: [i64; 3], // [leftclip, readlen, rightclip]
    mapq: i64,
}

fn cigardeletion_ref(
    chrom: &str,
    position: i64,
    cigar: &str,
    min_size: i64,
    max_size: i64,
) -> (Vec<CigarSv>, i64, [i64; 3]) {
    let mut reflen = 0i64;
    let mut readlen = 0i64;
    let mut leftclip = 0i64;
    let mut rightclip = 0i64;
    let mut deletions: Vec<CigarSv> = Vec::new();
    let mut insertions: Vec<CigarSv> = Vec::new();

    for (op, num) in parse_cigar_ops(cigar) {
        match op {
            'M' | 'N' | 'P' | '=' | 'X' => {
                readlen += num;
                reflen += num;
            }
            'I' => {
                if num >= min_size && num <= max_size {
                    insertions.push(CigarSv {
                        chrom: chrom.to_string(),
                        pos: position + reflen,
                        size: num,
                        kind: "I-cigar",
                        read_pos: readlen + leftclip,
                    });
                }
                readlen += num;
            }
            'D' => {
                if num >= min_size && num <= max_size {
                    deletions.push(CigarSv {
                        chrom: chrom.to_string(),
                        pos: position + reflen,
                        size: num,
                        kind: "D-cigar",
                        read_pos: readlen + leftclip,
                    });
                }
                reflen += num;
            }
            'S' | 'H' => {
                if readlen == 0 {
                    leftclip = num;
                } else {
                    rightclip = num;
                }
            }
            _ => {}
        }
    }

    // Merge nearby deletions within 500 bp.
    loop {
        if deletions.len() <= 1 {
            break;
        }
        let mut merged = false;
        let mut i = deletions.len() - 1;
        while i > 0 {
            let gap = deletions[i].pos - deletions[i - 1].pos - deletions[i - 1].size;
            if gap <= 500 {
                let comb_size = deletions[i - 1].size + deletions[i].size;
                deletions[i - 1].size = comb_size;
                deletions.remove(i);
                merged = true;
                break;
            }
            i -= 1;
        }
        if !merged {
            break;
        }
    }

    // Merge nearby insertions with adaptive window (200 / 400 / 600).
    loop {
        if insertions.len() <= 1 {
            break;
        }
        let mut merged = false;
        let mut i = insertions.len() - 1;
        while i > 0 {
            let gap = insertions[i].pos - insertions[i - 1].pos;
            let l1 = insertions[i].size;
            let l2 = insertions[i - 1].size;
            let mx = l1.max(l2);
            let w1 = if mx < 100 { 200 } else { 400 };
            let window = if w1 == 400 && mx < 500 {
                400
            } else if w1 == 200 {
                200
            } else {
                600
            };
            if gap <= window {
                insertions[i - 1].size = l1 + l2;
                insertions.remove(i);
                merged = true;
                break;
            }
            i -= 1;
        }
        if !merged {
            break;
        }
    }

    deletions.extend(insertions);
    (deletions, reflen, [leftclip, readlen, rightclip])
}

fn segmentdeletion_ref(segments: &[RefSeg], min_size: i64, max_size: i64) -> Vec<String> {
    let segs: Vec<&RefSeg> = segments
        .iter()
        .filter(|c| {
            let tot = (c.clip[0] + c.clip[1] + c.clip[2]) as f64;
            (c.clip[1] as f64) >= (0.05 * tot).min(20000.0)
        })
        .collect();
    if segs.len() <= 1 {
        return Vec::new();
    }
    let mut svcallset = Vec::new();

    for i in 0..segs.len() - 1 {
        let primary = segs[i];
        let chrom = &primary.chrom;
        let priflag = (primary.flag % 32) > 15;

        let mut samedirchr: Vec<&RefSeg> = Vec::new();
        let mut samechr: Vec<&RefSeg> = Vec::new();
        for &c in &segs[i + 1..] {
            if c.clip[1] < 300 || c.chrom != *chrom {
                continue;
            }
            let f = (c.flag % 32) > 15;
            if f != priflag {
                samechr.push(c);
            } else {
                samedirchr.push(c);
            }
        }

        for &c in &samedirchr {
            let (leftread, rightread) = if c.pos > primary.pos && c.refend - primary.refend > -200 {
                (primary, c)
            } else if c.pos < primary.pos && primary.refend - c.refend > -200 {
                (c, primary)
            } else {
                continue;
            };
            let leftinfo = leftread.clip;
            let rightinfo = rightread.clip;
            let window = 2000i64.min(leftinfo[1] / 2).min(rightinfo[1] / 2);
            if (rightread.pos - leftread.refend).abs() <= window {
                let overlap = rightread.pos - leftread.refend;
                let ins_size = rightinfo[0] - leftinfo[1] - leftinfo[0] - overlap;
                if ins_size >= min_size && ins_size <= max_size {
                    let rpos = if !priflag {
                        leftinfo[0] + leftinfo[1]
                    } else {
                        leftinfo[2]
                    };
                    svcallset.push(format!(
                        "{}\t{}\t{}\tI-segment\t{}\t{}\t{}\t{}",
                        chrom,
                        rightread.pos.min(leftread.refend),
                        ins_size,
                        primary.qname,
                        c.flag + primary.flag,
                        (c.mapq + primary.mapq) / 2,
                        rpos
                    ));
                }
            }
            let overlapmap = leftinfo[0] + leftinfo[1] - rightinfo[0];
            if overlapmap > -5000 && overlapmap < 5000 {
                let del_size = rightread.pos - leftread.refend + overlapmap;
                if del_size >= min_size && del_size <= max_size {
                    let rpos = if !priflag {
                        leftinfo[0] + leftinfo[1]
                    } else {
                        leftinfo[2]
                    };
                    svcallset.push(format!(
                        "{}\t{}\t{}\tD-segment\t{}\t{}\t{}\t{}",
                        chrom,
                        leftread.refend - overlapmap.max(0),
                        del_size,
                        primary.qname,
                        c.flag,
                        (c.mapq + primary.mapq) / 2,
                        rpos
                    ));
                }
            }
        }

        for &c in &samechr {
            let (leftread, rightread) = if c.pos > primary.pos && c.refend - primary.refend > -200 {
                (primary, c)
            } else if c.pos < primary.pos && primary.refend - c.refend > -200 {
                (c, primary)
            } else {
                continue;
            };
            let leftinfo = leftread.clip;
            let rightinfo = rightread.clip;
            let overlap_window = -2000;
            let window_max = 500;

            let overlapmap = rightinfo[0] + rightinfo[1] - leftinfo[2];
            if overlapmap > overlap_window
                && overlapmap < window_max
                && (rightread.refend - leftread.refend) >= 100.max(overlapmap)
            {
                let inv_size = rightread.refend - leftread.refend - overlapmap;
                if inv_size >= min_size && inv_size <= max_size {
                    let rpos = if leftread.flag % 32 < 16 {
                        leftinfo[0] + leftinfo[1]
                    } else {
                        leftinfo[2]
                    };
                    svcallset.push(format!(
                        "{}\t{}\t{}\tINV-segment\t{}\t{}\t{}\t{}",
                        chrom,
                        leftread.refend,
                        inv_size,
                        primary.qname,
                        c.flag,
                        (c.mapq + primary.mapq) / 2,
                        rpos
                    ));
                    continue;
                }
            }
            let overlapmap2 = rightinfo[1] + rightinfo[2] - leftinfo[0];
            if overlapmap2 > overlap_window
                && overlapmap2 < window_max
                && (rightread.pos - leftread.pos) >= 100.max(overlapmap2)
            {
                let inv_size = rightread.pos - leftread.pos - overlapmap2;
                if inv_size >= min_size && inv_size <= max_size {
                    let rpos = if leftread.flag % 32 < 16 {
                        leftinfo[0]
                    } else {
                        leftinfo[1] + leftinfo[2]
                    };
                    svcallset.push(format!(
                        "{}\t{}\t{}\tINV-segment\t{}\t{}\t{}\t{}",
                        chrom,
                        leftread.pos,
                        inv_size,
                        primary.qname,
                        c.flag,
                        (c.mapq + primary.mapq) / 2,
                        rpos
                    ));
                }
            }
        }
    }
    svcallset
}

fn detect_sam_ref(
    sam_path: &Path,
    outpath: &Path,
    min_size: i64,
    max_size: i64,
) -> std::io::Result<Vec<String>> {
    let reader = BufReader::new(fs::File::open(sam_path)?);
    let mut temp_out = BufWriter::new(fs::File::create(
        outpath.join("contig_to_ref.debreak.temp"),
    )?);
    let mut all_signals: Vec<String> = Vec::new();
    let mut lastname = String::new();
    let mut segments: Vec<RefSeg> = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        let flag: u16 = match cols[1].parse() {
            Ok(f) => f,
            Err(_) => continue,
        };
        if !matches!(flag, 0 | 16 | 4 | 256 | 272 | 2048 | 2064) {
            continue;
        }
        if flag == 4 || flag == 256 || flag == 272 {
            continue;
        }
        let qname = cols[0];
        let chrom = cols[2];
        let position: i64 = cols[3].parse().unwrap_or(0);
        let mapq: i64 = cols[4].parse().unwrap_or(0);
        let cigar = cols[5];
        let (cigarsv, reflen, clip) = cigardeletion_ref(chrom, position, cigar, min_size, max_size);

        let total_len = clip[0] + clip[1] + clip[2];
        if clip[1] < 10000 || (clip[1] as f64) < 0.01 * (total_len as f64) {
            continue;
        }

        let refend = position + reflen;
        if flag % 32 < 16 {
            for d in &cigarsv {
                let s = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    d.chrom, d.pos, d.size, d.kind, qname, flag, mapq, d.read_pos
                );
                writeln!(temp_out, "{s}")?;
                all_signals.push(s);
            }
        } else {
            for d in &cigarsv {
                let rpos = if d.kind.contains("I-cigar") {
                    total_len - d.read_pos - d.size
                } else {
                    total_len - d.read_pos
                };
                let s = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    d.chrom, d.pos, d.size, d.kind, qname, flag, mapq, rpos
                );
                writeln!(temp_out, "{s}")?;
                all_signals.push(s);
            }
        }

        let seg = RefSeg {
            qname: qname.to_string(),
            flag,
            chrom: chrom.to_string(),
            pos: position,
            refend,
            clip,
            mapq,
        };
        if qname != lastname {
            if segments.len() > 1 {
                for s in segmentdeletion_ref(&segments, min_size, max_size) {
                    writeln!(temp_out, "{s}")?;
                    all_signals.push(s);
                }
            }
            lastname = qname.to_string();
            segments = vec![seg];
        } else {
            segments.push(seg);
        }
    }
    if segments.len() > 1 {
        for s in segmentdeletion_ref(&segments, min_size, max_size) {
            writeln!(temp_out, "{s}")?;
            all_signals.push(s);
        }
    }
    temp_out.flush()?;
    Ok(all_signals)
}

// ---- Merge logic ported from debreak_merge.py ----

#[derive(Clone)]
struct MergeCand {
    chrom: String,
    pos: i64,
    len: i64,
    qual: f64,
    name: String,
}

#[derive(Clone)]
struct MergedEvent {
    chrom: String,
    pos: i64,
    len: i64,
    count: i64,
    qual: f64,
    sd: f64,
    names: String,
    tag: &'static str, // "Unique" or "CompoundSV"
}

fn std_dev(vals: &[i64]) -> f64 {
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<i64>() as f64 / n;
    let var: f64 = vals.iter().map(|&v| (v as f64 - mean).powi(2) / n).sum();
    var.sqrt()
}

fn mergeinfo_oneevent(mut candi: Vec<MergeCand>, min_support: usize) -> Option<MergedEvent> {
    candi.sort_by_key(|c| c.len);
    while candi.len() + 2 > min_support {
        let mid_len = candi[candi.len() / 2].len as f64;
        if (candi.last().unwrap().len as f64) > 1.5 * mid_len {
            candi.pop();
            continue;
        }
        if mid_len > 1.5 * (candi[0].len as f64) {
            candi.remove(0);
            continue;
        }
        break;
    }
    if candi.len() < min_support {
        return None;
    }
    let chrom = candi[0].chrom.clone();
    let pos = candi.iter().map(|c| c.pos).sum::<i64>() / candi.len() as i64;
    let len_vals: Vec<i64> = candi.iter().map(|c| c.len).collect();
    let sd = std_dev(&len_vals);
    let len = len_vals.iter().sum::<i64>() / candi.len() as i64;
    let qual = candi.iter().map(|c| c.qual).sum::<f64>() / candi.len() as f64;
    let names = candi
        .iter()
        .map(|c| c.name.as_str())
        .collect::<Vec<_>>()
        .join(";");
    Some(MergedEvent {
        chrom,
        pos,
        len,
        count: candi.len() as i64,
        qual,
        sd,
        names,
        tag: "Unique",
    })
}

fn assign_candi_insertion(
    candi: &[MergeCand],
    mean1: i64,
    mean2: i64,
) -> (Vec<MergeCand>, Vec<MergeCand>, i64, i64) {
    let mut g1 = Vec::new();
    let mut g2 = Vec::new();
    for c in candi {
        if (c.len - mean1).abs() <= (mean2 - c.len).abs() {
            g1.push(c.clone());
        } else {
            g2.push(c.clone());
        }
    }
    let m1 = if g1.is_empty() {
        0
    } else {
        g1.iter().map(|c| c.len).sum::<i64>() / g1.len() as i64
    };
    let m2 = if g2.is_empty() {
        0
    } else {
        g2.iter().map(|c| c.len).sum::<i64>() / g2.len() as i64
    };
    (g1, g2, m1, m2)
}

fn mergeinfo_insertion(mut candi: Vec<MergeCand>, min_support: usize) -> Vec<MergedEvent> {
    candi.sort_by_key(|c| c.len);
    if (candi.len() as f64) >= 1.5 * min_support as f64 {
        let upper = candi[candi.len() * 3 / 4].len;
        let lower = candi[candi.len() / 4].len;
        if upper > 3 * lower {
            let (g1, g2, m1, m2) = assign_candi_insertion(&candi, upper, lower);
            let (_g1, _g2, m1, m2) = if !g1.is_empty() && !g2.is_empty() {
                assign_candi_insertion(&candi, m1, m2)
            } else {
                (g1, g2, m1, m2)
            };
            let (g1, g2, _, _) = assign_candi_insertion(&candi, m1, m2);
            let mut merged = Vec::new();
            if g1.len() >= min_support
                && let Some(e) = mergeinfo_oneevent(g1, min_support)
            {
                merged.push(e);
            }
            if g2.len() >= min_support
                && let Some(e) = mergeinfo_oneevent(g2, min_support)
            {
                merged.push(e);
            }
            if merged.len() == 2 {
                let winner = if merged[0].count >= merged[1].count {
                    merged.swap_remove(0)
                } else {
                    merged.swap_remove(1)
                };
                return vec![MergedEvent {
                    tag: "CompoundSV",
                    ..winner
                }];
            }
            if merged.len() == 1 {
                merged[0].tag = "Unique";
                return merged;
            }
            return Vec::new();
        }
    }
    mergeinfo_oneevent(candi, min_support).into_iter().collect()
}

fn counttime_events(mut samechrom: Vec<MergeCand>, min_support: usize) -> Vec<MergedEvent> {
    if samechrom.is_empty() {
        return Vec::new();
    }
    samechrom.sort_by_key(|c| (c.pos, c.len));
    let mut out = Vec::new();
    let mut start = samechrom[0].pos;
    let mut candi: Vec<MergeCand> = Vec::new();
    let mut lengths: Vec<i64> = Vec::new();
    let mut window = 100i64;

    for event in samechrom {
        if event.pos <= start + window {
            lengths.push(event.len);
            candi.push(event);
            continue;
        }
        if window == 100 {
            let avg = lengths.iter().sum::<i64>() / lengths.len() as i64;
            window = if avg <= 100 {
                200
            } else if avg <= 500 {
                400
            } else {
                800
            };
            if event.pos <= start + window {
                lengths.push(event.len);
                candi.push(event);
                continue;
            }
        }
        if candi.len() >= min_support {
            out.extend(mergeinfo_insertion(candi, min_support));
        }
        start = event.pos;
        lengths = vec![event.len];
        candi = vec![event];
        window = 100;
    }
    if candi.len() >= min_support {
        out.extend(mergeinfo_insertion(candi, min_support));
    }
    out
}

fn m_samechr(mut samechrom: Vec<MergedEvent>, is_deletion: bool) -> Vec<MergedEvent> {
    if samechrom.is_empty() {
        return Vec::new();
    }
    samechrom.sort_by_key(|e| e.pos);
    let sentinel = MergedEvent {
        chrom: "last_end".to_string(),
        pos: 999_999_999_999,
        len: 999_999_999_999,
        count: 1,
        qual: 60.0,
        sd: 0.0,
        names: String::new(),
        tag: "Unique",
    };
    samechrom.push(sentinel);

    let mut out = Vec::new();
    let mut candi: Vec<MergedEvent> = Vec::new();
    let mut last = samechrom[0].clone();

    for event in samechrom {
        let maxlen = event.len.max(last.len);
        let window = maxlen.saturating_add(10).clamp(300, 800);
        let cond = if is_deletion {
            event.pos < last.pos + last.len + 200 && (event.pos - last.pos) < window
        } else {
            event.pos < last.pos + window
        };
        if cond {
            candi.push(event.clone());
            if is_deletion {
                last = event;
            } else {
                last = candi.iter().max_by_key(|e| e.len).unwrap().clone();
            }
            continue;
        }
        if candi.len() == 1 {
            out.push(candi.pop().unwrap());
        } else if !candi.is_empty() {
            if is_deletion {
                candi.sort_by_key(|e| std::cmp::Reverse((e.count, e.len)));
            } else {
                candi.sort_by_key(|e| std::cmp::Reverse(e.len));
            }
            let chrom = candi[0].chrom.clone();
            let mut pos = 0i64;
            let mut len = 0i64;
            let mut count = 0i64;
            let mut qual = 0.0f64;
            let mut sd = 0.0f64;
            let mut names = Vec::new();
            for can in &candi {
                if (can.len as f64) >= 0.5 * (len as f64) {
                    let cc = can.count;
                    pos = (pos * count + can.pos * cc) / (count + cc);
                    len = (len * count + can.len * cc) / (count + cc);
                    qual = (qual * count as f64 + can.qual * cc as f64) / (count + cc) as f64;
                    sd = (sd * count as f64 + can.sd * cc as f64) / (count + cc) as f64;
                    names.push(can.names.as_str());
                    count += cc;
                }
            }
            out.push(MergedEvent {
                chrom,
                pos,
                len,
                count,
                qual,
                sd,
                names: names.join(";"),
                tag: "Unique",
            });
        }
        last = event.clone();
        candi = vec![event];
    }
    out
}

fn merge_chrom(
    raw: Vec<MergeCand>,
    is_deletion: bool,
    sv_label: &'static str,
) -> Vec<(String, i64, i64, &'static str)> {
    let min_support = 1usize;
    let events = counttime_events(raw, min_support);
    let mut real = Vec::new();
    let mut comp = Vec::new();
    for e in events {
        if e.tag == "CompoundSV" {
            comp.push(e);
        } else {
            real.push(e);
        }
    }
    let mut cleaned = m_samechr(real, is_deletion);
    cleaned.extend(comp);
    cleaned.sort_by_key(|e| (e.pos, e.len));
    cleaned
        .into_iter()
        .filter(|e| e.count >= 1 && e.count <= 30)
        .map(|e| (e.chrom, e.pos, e.len, sv_label))
        .collect()
}

fn merge_and_write_ref_svs(
    outpath: &Path,
    ref_chroms: &[String],
    signals: &[String],
) -> std::io::Result<()> {
    let chrom_set: HashSet<&str> = ref_chroms.iter().map(|s| s.as_str()).collect();
    let mut by_kind_chrom: HashMap<(&str, &str), Vec<MergeCand>> = HashMap::new();

    for line in signals {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 7 || !chrom_set.contains(cols[0]) {
            continue;
        }
        let kind = if cols[3].contains("D-") {
            "del"
        } else if cols[3].contains("I-") {
            "ins"
        } else if cols[3].contains("DUP-") {
            "dup"
        } else if cols[3].contains("INV-") {
            "inv"
        } else {
            continue;
        };
        let cand = MergeCand {
            chrom: cols[0].to_string(),
            pos: cols[1].parse().unwrap_or(0),
            len: cols[2].parse().unwrap_or(0),
            qual: cols[6].parse().unwrap_or(0.0),
            name: cols[4].to_string(),
        };
        by_kind_chrom.entry((kind, cols[0])).or_default().push(cand);
    }

    let mut alldel = Vec::new();
    let mut allins = Vec::new();
    let mut allinv = Vec::new();

    for chrom in ref_chroms {
        if let Some(c) = by_kind_chrom.remove(&("ins", chrom.as_str())) {
            allins.extend(merge_chrom(c, false, "Ins"));
        }
        if let Some(c) = by_kind_chrom.remove(&("del", chrom.as_str())) {
            alldel.extend(merge_chrom(c, true, "Del"));
        }
        if let Some(c) = by_kind_chrom.remove(&("dup", chrom.as_str())) {
            allins.extend(merge_chrom(c, true, "Dup"));
        }
        if let Some(c) = by_kind_chrom.remove(&("inv", chrom.as_str())) {
            allinv.extend(merge_chrom(c, false, "Inv"));
        }
    }

    let ndel = alldel.len();
    let nins = allins.len();
    let ninv = allinv.len();

    let mut allsv = Vec::with_capacity(ndel + nins);
    allsv.extend(alldel);
    allsv.extend(allins);
    allsv.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));

    let mut bed = BufWriter::new(fs::File::create(outpath.join("structural_errors_ref.bed"))?);
    for (chrom, pos, len, label) in &allsv {
        if *label == "Ins" || *label == "Dup" {
            writeln!(bed, "{}\t{}\t{}\tExpansion", chrom, pos, pos + len)?;
        } else if *label == "Del" {
            writeln!(
                bed,
                "{}\t{}\t{}\tCollapse\tSize={}",
                chrom,
                pos,
                pos + 1,
                len
            )?;
        }
    }
    for (chrom, pos, len, _) in &allinv {
        writeln!(bed, "{}\t{}\t{}\tInversion", chrom, pos, pos + len)?;
    }
    bed.flush()?;

    let mut s = fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    writeln!(s, "Assembly errors from contig to reference:")?;
    writeln!(s, "Number of assembly collapse\t{ndel}")?;
    writeln!(s, "Number of assembly expansion\t{nins}")?;
    write!(s, "Number of assembly inversion\t{ninv}\n\n\n")?;
    Ok(())
}

// ---- Step 4: basepair_error_ref (denovo_static.basepair_error_ref) ----

fn basepair_error_ref(
    sam_path: &Path,
    outpath: &Path,
    longest_contig: &str,
) -> std::io::Result<()> {
    let reader = BufReader::new(fs::File::open(sam_path)?);
    let mut mismatch: u64 = 0;
    let mut total_len: u64 = 0;
    let mut ins: u64 = 0;
    let mut dels: u64 = 0;
    let mut snp: u64 = 0;
    let mut svs: Vec<String> = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        if cols[0] != longest_contig
            || cols[1] == "256"
            || cols[1] == "272"
            || cols[1] == "4"
            || cols[5] == "*"
        {
            continue;
        }
        let chrom = cols[2];
        let pos: i64 = cols[3].parse().unwrap_or(0);
        let mut length: i64 = 0;

        for (op, n) in parse_cigar_ops(cols[5]) {
            match op {
                'S' | 'H' => {}
                'M' | '=' => length += n,
                'X' => {
                    if n == 1 {
                        svs.push(format!(
                            "{}\t{}\t{}\tSNP",
                            chrom,
                            pos + length,
                            pos + length
                        ));
                    } else {
                        svs.push(format!(
                            "{}\t{}\t{}\tMNP\tsize={}",
                            chrom,
                            pos + length,
                            pos + length + n - 1,
                            n
                        ));
                    }
                    length += n;
                    mismatch += n as u64;
                    snp += 1;
                }
                'I' => {
                    if n <= 10 {
                        svs.push(format!(
                            "{}\t{}\t{}\tExpansion\tsize={}",
                            chrom,
                            pos + length,
                            pos + length + 1,
                            n
                        ));
                        mismatch += n as u64;
                        ins += 1;
                    }
                }
                'D' => {
                    if n <= 10 {
                        svs.push(format!(
                            "{}\t{}\t{}\tCollapse",
                            chrom,
                            pos + length,
                            pos + length + n
                        ));
                        mismatch += n as u64;
                        dels += 1;
                    }
                    length += n;
                }
                _ => {}
            }
        }
        total_len += length as u64;
    }

    let accuracy = if total_len > 0 {
        ((1.0 - mismatch as f64 / total_len as f64) * 10000.0).round() / 10000.0
    } else {
        0.0
    };

    let mut s = fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    writeln!(
        s,
        "Base pair accuracy of longest contig from contig to reference:"
    )?;
    writeln!(s, "Number of small assembly collapse\t{dels}")?;
    writeln!(s, "Number of small assembly extension\t{ins}")?;
    writeln!(s, "Number of single basepair error\t{snp}")?;
    write!(s, "Base pair accuracy\t{}\n\n\n", pyfmt::repr(accuracy))?;

    let mut bed = BufWriter::new(fs::File::create(outpath.join("small_scale_error_ref.bed"))?);
    for row in svs {
        writeln!(bed, "{row}")?;
    }
    bed.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coverage_sweep_handles_overlaps() {
        let mut m = HashMap::new();
        // [0,10), [5,15), [7,12) on chr1:
        // [0,5): depth 1 (5), [5,7): depth 2 (2), [7,10): depth 3 (3),
        // [10,12): depth 2 (2), [12,15): depth 1 (3) => (8, 4, 3).
        m.insert("chr1".to_string(), vec![(0, 10), (5, 15), (7, 12)]);
        assert_eq!(count_ref_coverage(&m), (8, 4, 3));
    }

    #[test]
    fn basepair_error_ref_parses_eqx_cigar() {
        let dir = std::env::temp_dir().join(format!("rustyspector_ref_bp_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("summary_statistics"), "").unwrap();
        let sam = dir.join("contig_to_ref.sam");
        fs::write(
            &sam,
            "@HD\tVN:1.6\n@SQ\tSN:ref1\tLN:100\nctg_longest\t0\tref1\t10\t60\t5=1X2=1I3=2D5=\t*\t0\t0\t*\t*\n",
        )
        .unwrap();

        basepair_error_ref(&sam, &dir, "ctg_longest").unwrap();
        let bed = fs::read_to_string(dir.join("small_scale_error_ref.bed")).unwrap();
        assert!(bed.contains("ref1\t15\t15\tSNP"));
        assert!(bed.contains("ref1\t18\t19\tExpansion\tsize=1"));
        assert!(bed.contains("ref1\t21\t23\tCollapse"));
        let summary = fs::read_to_string(dir.join("summary_statistics")).unwrap();
        assert!(summary.contains("Number of small assembly collapse\t1\n"));
        assert!(summary.contains("Number of small assembly extension\t1\n"));
        assert!(summary.contains("Number of single basepair error\t1\n"));
        let _ = fs::remove_dir_all(&dir);
    }
}
